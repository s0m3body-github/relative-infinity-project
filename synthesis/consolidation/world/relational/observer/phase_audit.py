"""Portable verification of the exported-memory reports and corrected detuning diagnostic."""
import json
from math import cos, sin, pi
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp
from rip_queue.data import sha
from ..reflector.batch import run, tests
from . import phase, geometry, drift, alignment, motion, revisit

HERE = Path(__file__).parent
STUDIES = dict(phase=phase,geometry=geometry,drift=drift,alignment=alignment,
               motion=motion,revisit=revisit)
FILES = [HERE/f"observer-{name}.json" for name in STUDIES]
FILES += [Path(f"rip_queue/studies/observer-{name}.json") for name in STUDIES]
FILES += [HERE/"initial-geometry.json",HERE/"phase-regression.json"]
GROUPS = {f"d{d}-w{w}":(d,w) for d in (-1,1,10) for w in (0,128,1024)}
PARTS = ("tests","audit",*GROUPS)


def data(name):
    return json.loads((HERE/(name+".json")).read_bytes())


def audit():
    sources,counts,failures = {},{},{}
    for name in (*STUDIES,"regression"):
        z = data("phase-regression" if name=="regression" else "observer-"+name)
        for key,digest in z["sources"].items():
            path = key.removeprefix("/project/")
            if sha(path)!=digest:
                raise ValueError(path)
            sources[path] = digest
        if name=="regression":
            if (z["flags"] or len(z["cases"])!=261 or z["tests"]["tests"]!=1012 or
                    any(x["changed"] for x in z["scores"].values())):
                raise ValueError("historical comparison")
            continue
        plan = Path("rip_queue/studies")/f"observer-{name}.json"
        parts = json.loads(plan.read_bytes())["stages"][0]["grid"]["part"]
        if z["results"].keys()!=set(parts) or len(z["inputs"])!=len(parts):
            raise ValueError("missing "+name)
        counts[name] = len(parts)
        check = STUDIES[name].review(z["results"])
        if json.loads(json.dumps(check,allow_nan=False))!=z["audit"]:
            raise ValueError("changed review "+name)
        findings = {p:v["flags"] for p,v in z["results"].items() if v["flags"]}
        if check["flags"]:
            findings["review"] = check["flags"]
        if findings!=z["flags"]:
            raise ValueError("missing adverse record")
        if findings:
            failures[name] = sorted(findings)
    if data("initial-geometry")["counts"]["failed"]!=28:
        raise ValueError("missing original failure")
    return dict(sources=sources,counts=counts,retained=failures,flags=[])


def diagnostic(d,w):
    archived = data("observer-drift")["results"]
    updated = data("observer-revisit")["results"]
    rows,flags = {},[]
    for n in (0,1,9,10,17):
        key = f"{d}-{w}-{n}"
        trial = archived[key]
        old = trial["witness"]
        delta = d/1000.
        chi = delta*(trial["data"][-1]["centre"]-.5)
        u = -2*cos(n*pi/9-pi/45)
        initial = [-1.,1.,0.,u*cos(chi),-u*sin(chi)]
        sol = solve_ivp(drift.relative,(0.,16.5),initial,args=(delta,),method="DOP853",
                        rtol=2.e-12,atol=2.e-14,max_step=.025,dense_output=True)
        if not sol.success:
            raise ArithmeticError(sol.message)
        radii = np.sum(sol.y[2:]**2,axis=0)
        error = float(np.max(abs(radii-u*u)))
        residual = max(abs(sol.y[1,-1]-old["p"]),abs(1-sol.y[2,-1]/2-old["norm"]))
        if error>=1.e-8 or residual>=1.e-8:
            flags.append(key)
        row = dict(initial_radius2=u*u,old=old["radius_error"],corrected_error=error,
                   endpoint_difference=residual)
        if d==10 and w==0 and n in (0,1,17):
            new = updated["detuned-"+str(n)]["data"][-1]["records"]
            # Compare at elapsed 4, before a returning carrier reaches the body.
            r,p,c,s,j = sol.sol(4.)
            early = new["4"]
            late = new["16"]
            before = max(abs(early["p"][1]-p),abs(early["actions"][2]-(1-c/2)),
                         abs(early["x"][1]-early["x"][2]-r))
            row.update(early_difference=before,body_before=early["actions"][0],
                       body_after=late["actions"][0],blank_after=late["actions"][1],
                       ref_after=late["actions"][2])
            if before>=1.e-4:
                flags.append(key+" before")
        rows[key] = row
    return dict(diagnostics=rows,flags=flags)


def evaluate(part):
    if part=="audit":
        return audit()
    if part=="tests":
        return tests("simulator.test_observation","simulator.test_physical_memory",
                     *(__package__+".test_"+key for key in STUDIES))
    return diagnostic(*GROUPS[part])


def review(rows):
    all_rows = [v for k in GROUPS for v in rows[k]["diagnostics"].values()]
    return dict(checked=len(all_rows),radius=max(x["corrected_error"] for x in all_rows),
                endpoint=max(x["endpoint_difference"] for x in all_rows),
                before_return=max(x.get("early_difference",0.) for x in all_rows),
                retained=rows["audit"]["retained"],flags=[])


if __name__=="__main__":
    if sys.argv[1:2]==["--queue"]:
        del sys.argv[1]
        run("observer-phase-audit",PARTS,FILES,evaluate,review)
    else:
        results = {}
        for part in sys.argv[1:] or PARTS:
            if part not in PARTS:
                raise SystemExit("unknown case "+part)
            results[part] = evaluate(part)
            print(part,json.dumps(results[part],indent=2))
            if results[part]["flags"]:
                raise SystemExit("inspect audit results")
        if set(results)==set(PARTS):
            print(json.dumps(review(results),indent=2))
