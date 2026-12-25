"""Audit the archived grids and replay the challenging displacement edges."""
from fractions import Fraction
import hashlib
from itertools import product
import json
from math import cos, radians, sin, sqrt, pi
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from ..reflector.batch import run, tests
from . import isolation_bounds as calc, isolation_margin as margin
from . import isolated_world as world, isolation_ode as ode, isolation, phase_audit

HERE = Path(__file__).parent
GRIDS = {"observer-isolation-bounds":calc, "observer-isolation":isolation,
         "observer-isolation-margin":margin}
INVENTORY = Path("rip_queue/studies")
FILES = ([HERE/(name+".json") for name in GRIDS]
         + [INVENTORY/(name+".json") for name in GRIDS]
         + [HERE/name for name in ("isolation-regression.json","phase-regression.json",
             "observer-phase-audit.json","phase_audit.py","isolation-inventory.json",
             "isolation-legacy-inputs.json","isolation-first-audit.json")])
PARTS = ["files","budgets","tests","intervals"]+[f"{k}-{n}" for k in (1,3) for n in range(18)]


def read(name):
    return json.loads((HERE/(name+".json")).read_bytes())


def compare_fields(before,after,path=""):
    """Keep all unequal leaves, and reject structural or non-numeric changes."""
    if type(before) is not type(after):
        raise ValueError(path)
    if isinstance(before,dict):
        if before.keys()!=after.keys():
            raise ValueError(path)
        for key in before:
            yield from compare_fields(before[key],after[key],path+"/"+key)
    elif isinstance(before,list):
        for i,(a,b) in enumerate(zip(before,after,strict=True)):
            yield from compare_fields(a,b,path+"/"+str(i))
    elif before!=after:
        if not isinstance(before,float):
            raise ValueError(path)
        yield path,after-before


def historical(before,after):
    """Compare verdicts exactly and account separately for nonidentical bytes."""
    if (before["tests"]!=after["tests"] or before["cases"]!=after["cases"] or
            before["flags"] or after["flags"] or len(after["cases"])!=261):
        raise ValueError("historical tests or scores")
    saved = read("isolation-legacy-inputs")
    output = {}
    for prep,a in before["scores"].items():
        b = after["scores"][prep]
        if dict(a,reports=None)!=dict(b,reports=None):
            raise ValueError("parity register "+prep)
        pair = []
        for result,score in ((before,a),(after,b)):
            [(job,trial)] = [(job,entry) for job,entry in saved.items()
                             if entry["reports"]==score["reports"] and entry["preparation"]==prep]
            if job not in result["inputs"] or trial["digests"].keys()!=result["cases"].keys():
                raise ValueError("unmatched packet")
            for name,data in trial["cases"].items():
                raw = json.dumps(data,sort_keys=True,allow_nan=False,separators=(",",":")).encode()
                if hashlib.sha256(raw).hexdigest()!=trial["digests"][name]:
                    raise ValueError("unmatched raw report "+name)
            pair.append(trial)
        old,new = pair
        different = {n for n in old["digests"] if old["digests"][n]!=new["digests"][n]}
        if different!=old["cases"].keys() or different!=new["cases"].keys():
            raise ValueError("unaccounted report digest")
        changes = {}
        for name in sorted(different):
            x,y = old["cases"][name],new["cases"][name]
            delta = dict(compare_fields(x,y))
            shifts = []
            for p,q in zip(x["comparison"]["points"],y["comparison"]["points"],strict=True):
                if (p["observed"],p["observed_se"])!=(q["observed"],q["observed_se"]):
                    raise ValueError("changed observation")
                for model in ("hajduch","standard"):
                    shifts.append(abs(q[model]-p[model])/p["observed_se"])
            changes[name] = dict(deltas=delta,reading_shift_in_errors=max(shifts))
        output[prep]=changes
    return output


def integrity():
    sources = {}
    counts = {}
    for name,module in [*GRIDS.items(),("isolation-regression",None)]:
        obj = read(name)
        for key,digest in obj["sources"].items():
            path = key.removeprefix("/project/")
            if sha(path)!=digest:
                raise ValueError(path)
            sources[path] = digest
        if module is None:
            changes = historical(read("phase-regression"),obj)
            continue
        parts = json.loads((INVENTORY/(name+".json")).read_bytes())["stages"][0]["grid"]["part"]
        if len(set(parts))!=len(parts) or set(parts)!=obj["results"].keys() or len(obj["inputs"])!=len(parts):
            raise ValueError("incomplete "+name)
        if obj["flags"] or any(x["flags"] for x in obj["results"].values()):
            raise ValueError("unresolved "+name)
        if json.loads(json.dumps(module.review(obj["results"]),allow_nan=False))!=obj["audit"]:
            raise ValueError("changed review "+name)
        counts[name] = len(parts)
    before = phase_audit.audit()
    if sorted(before["retained"]["motion"])!=sorted(read("observer-phase-audit")["audit"]["retained"]["motion"]):
        raise ValueError("adverse cases")
    if read("isolation-first-audit")["counts"]!={"completed":38,"failed":3}:
        raise ValueError("missing first audit")
    return dict(counts=counts,sources=sources,previous=before["retained"],
                historical_differences=changes,flags=[])


def budgets():
    flags = []
    worst = dict(energy=0., action=0., momentum=0., reference_force=0., state=0.)
    counts = dict(traces=0, coarser=0)
    for part,r in read("observer-isolation")["results"].items():
        if part=="tests":
            continue
        n,k,gain,eta,mode = r["preparation"]
        e,p,a = r["budget"]
        expected = 26+n*(gain-1)-(2 if mode=="dark" else 0)
        if max(abs(p-22),abs(a-expected),abs(e-(expected+11+k**-2)))>=1.e-10:
            flags.append("launch "+part)
        end = r["levels"][-1]
        counts["coarser"] += sum(bool(level["flags"]) for level in r["levels"][:-1])
        if (len(r["levels"])<2 or end["flags"] or end["monitors"][0]<=0 or
                end["monitors"][1]<=1 or end["change"]>=1.e-5):
            flags.append("refinement "+part)
        worst["reference_force"] = max(worst["reference_force"],end["monitors"][2])
        for z in (r["trace"], r["ode"]):
            if z is None:
                continue
            counts["traces"] += 1
            moments = np.array(z["final_xp"])[:,1]
            actions = sum(z["action"])+z["writer_action"]
            energies = sum(z["kinetic"])+z["writer_kinetic"]+actions
            # Every incoming writer is real, so J_body=0 during its traversal.
            worst["momentum"] = max(worst["momentum"],float(abs(21+sum(moments)-p)))
            worst["action"] = max(worst["action"],abs(actions-a))
            worst["energy"] = max(worst["energy"],abs(energies-e))
            if mode!="unreset":
                body = np.array(z["body"])
                target = np.zeros_like(body[1:])
                target[:,0,0] = world.setup(mode)[2]
                target[:2,2,0] = 1.
                target[2:,2,0],target[2:,3,0] = .5,sqrt(.75)
                worst["state"] = max(worst["state"],float(np.max(abs(body[1:]-target))))
    if (worst["energy"]>=2.e-5 or worst["action"]>=1.e-8 or worst["momentum"]>=1.e-9 or
            worst["state"]>=1.e-7 or worst["reference_force"]>=1.e-10):
        flags.append("budget or matched state")
    return dict(maxima=worst,counts=counts,flags=flags)


def agm(n,gain,eta):
    # Independent arithmetic-geometric mean formula for the transit time.
    c = cos(radians(20*n*gain-4))
    m = pi*c*(cos(radians(eta))-sqrt(255)*sin(radians(eta)))/4
    a,b = 1.,sqrt(1-m)
    for _ in range(7):
        a,b = (a+b)/2,sqrt(a*b)
    return 1/a-1


def intervals():
    worst = 0.
    count = 0
    data = read("observer-isolation-bounds")["results"]
    for row in [*(data[f"gap-{i}"] for i in calc.GAPS), *data["phase-limit"]["brackets"]]:
        phase = row["phase_degrees"]
        for n,bounds in enumerate(row["bounds_scaled"]):
            # No arc in the calibrated range crosses a multiple of pi.
            values = [agm(n,g,t) for g,t in product((.99,1.01),(-phase,phase))]
            for value,(a,b) in zip((min(values),max(values)),bounds,strict=True):
                worst = max(worst,abs(value-a/row["scale"]),abs(value-b/row["scale"]))
                count += 1
        # JSON stores each two-integer endpoint tuple as a list.
        exact = json.loads(json.dumps(calc.gap(Fraction(str(phase))*1000)))
        if any(row[key]!=v for key,v in exact.items()):
            raise ValueError("interval replay")
    for k in (1,3):
        for n in range(18):
            row = read("observer-isolation-margin")["results"][f"{k}-{n}"]
            repeated = margin.certificate(k,n)
            if any(row[key]!=v for key,v in repeated.items()):
                raise ValueError("decision replay")
    return dict(count=count,max_AGM=worst,flags=[] if worst<1.e-12 else ["AGM"])


def corner(k,n):
    # Retrospective stress test. Use the smaller d at the slow on-label,
    # and the larger d elsewhere. All shifts are initial positions.
    choose = min if (k,n)==(3,0) else max
    d,gain,eta,shift = choose((agm(n,g,e)-s,g,e,s)
                            for g,e,s in product((.99,1.01),(-.03,.03),(-.001,.001)))
    def scene():
        state = world.prepare(n,k,gain,eta)
        state[0][[world.S,world.C]] += shift
        return state
    times = world.cuts("nominal")
    direct = ode.integrate(scene(),times)
    history = []
    target = 1./3 if (k,n)==(3,0) else 0.
    limits = read("observer-isolation-margin")["results"][f"{k}-{n}"]["levels"][-1]
    lo,hi = limits["lower"]/margin.U,limits["upper"]/margin.U
    exact = calc.overlap(d,1./k)
    for size in (128,256,512,1024,2048,4096):
        y,initial,errors,monitors = world.integrate(*scene(),times,size)
        displacement = float(y[-1,world.R,0].real-12.)
        action = float(abs(y[-1,world.C,5])**2)
        speed = float(y[-1,world.T,1].real)
        independent = float(np.max(abs(y-direct)))
        check = [("budget",np.all(errors<[2.e-5,1.e-9,1.e-8])),
                 ("return",monitors[0]>0 and monitors[1]>1),
                 ("target",abs(speed-target)<1.e-5),
                 ("contact",abs(y[-1,world.T,0]-y[-1,world.C,0])>1),
                 ("comparison",independent<5.e-5),
                 ("action",lo<=exact<=hi and abs(action-exact)<1.e-5),
                 ("position",abs(displacement-d-shift)<1.e-5),
                 ("speed",abs(y[-1,world.R,1])<5.e-7),
                 ("state",isolation.state_error(y[3:,world.O],pi/3)<1.e-7)]
        if history:
            prev = history[-1]
            check.append(("mesh",max(abs(action-prev["action"]),abs(speed-prev["speed"]),
                                     abs(displacement-prev["d"]))<1.e-5))
        flags = [code for code,ok in check if not ok]
        history.append(dict(size=size,d=displacement,action=action,speed=speed,errors=errors.tolist(),
                            independent=independent,flags=flags))
        if len(history)>1 and not flags:
            break
    return dict(k=k,n=n,gain=gain,eta=eta,shift=shift,effective=d,expected=float(exact),
                initial=initial,levels=history,direct_speed=float(direct[-1,world.T,1].real),
                direct_action=float(abs(direct[-1,world.C,5])**2),flags=flags)


def evaluate(part):
    if part=="tests":
        return tests("simulator.test_observation","simulator.test_physical_memory",
                     *(__package__+".test_"+key for key in phase_audit.STUDIES),
                     *(__package__+".test_"+key for key in
                       ("isolation_bounds","isolated_world","isolation_margin")))
    if part=="files":
        return integrity()
    if part=="budgets":
        return budgets()
    if part=="intervals":
        return intervals()
    return corner(*map(int,part.split("-")))


def review(rows):
    corners = [rows[p] for p in PARTS[4:]]
    return dict(launched=[[z["k"],z["n"]] for z in corners if z["levels"][-1]["speed"]>.1],
                earlier=sum(bool(level["flags"]) for z in corners for level in z["levels"][:-1]),
                max_ode=max(z["levels"][-1]["independent"] for z in corners),
                max_errors=np.max([z["levels"][-1]["errors"] for z in corners],axis=0).tolist(),
                flags=[p for p in PARTS if rows[p]["flags"]])


if __name__=="__main__":
    if sys.argv[1:2]==["--queue"]:
        del sys.argv[1]
        run("observer-isolation-audit",PARTS,FILES,evaluate,review)
    else:
        for part in sys.argv[1:] or PARTS[:4]:
            if part not in PARTS:
                raise SystemExit("unknown case "+part)
            result = evaluate(part)
            print(part,json.dumps(result,allow_nan=False))
            if result["flags"]:
                raise SystemExit("inspect "+part)
