"""Use the published instruments on the two reaction laws, with no case-specific strength."""
import json
from math import cos, radians, tau
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict, work
from .. import edition as ed
from . import field, study as s

r = ed.r
KINDS = ("direct","stored")
CHANGED = {s.TARGETS[n] for n in s.NAMES[:4]}
GROUPS = ("pulsars","projected","distant")
GRID = dict(part=["field",*ed.GRID["part"]])
FILES = ("replay.py","field.py","test_field.py","forward.json","periodic.json")
SOURCES = {**ed.SOURCES,**s.SOURCES,**{p:sha(s.HERE/p) for p in FILES}}


def rate(orbit,kind):
    freq = tau/orbit.period
    total = orbit.m1+orbit.m2
    v = (total*freq)**(1/3)
    # Derive the weak strength from the clock and the ruler in this family.
    clock,_,ruler = r.weak()
    coefficient = field.coefficients(clock,ruler)["reaction"]
    if coefficient!=float(field.calibrate()["reaction"]):
        raise ArithmeticError("static and radiating couplings disagree")
    scale = coefficient*(orbit.m1*orbit.m2/total**2)*v**5
    output = s.law.evaluate(orbit.e,2*v,kind,8192)
    if output["closure"]>2.e-9:
        raise ArithmeticError("unbalanced reaction")
    return -3*tau*scale*s.law.reference(orbit.e)[0]*output["work_ratio"],output["work_ratio"]


def read(case,row,kind):
    if case not in CHANGED:
        return r.read(case,row)
    if case in r.G["pulsars"]:
        name = case[:5]
        rec = s.old.entry(name,"crossing")
        if rec["comparison"]!=row["comparison"] or rec["criterion"]!=row["criterion"]:
            raise ValueError("protocol mismatch")
        b = r.crossing.binary(name)
        dp,power = rate(b,kind)
        external = rec.get("external_fs",{}).get("markers",{}).get("NE2025",{}).get("external_fs",0)
        y = dp*1.e15+external
        limits = r.crossing.bounds(s.old.settings(name,rec))[0] if kind=="stored" else s.old.I(1)
        test = s.old.compare(rec,power,limits)
        if abs(y-test["prediction"])>1.e-5:
            raise ValueError("changed central calibration")
        return [y],test["outcome"]=="pass",dict(**test,force=y)
    lo,hi = r.measured_band(row)
    if case=="j0737-two-orbits":
        b = ed.more.b
        def projected(v):
            x,y,p,e,t = map(float,v)
            T = p*b.DAY
            total = (tau/T)**2*((x+y)/cos(radians(t)))**3
            return 1.e12*rate(r.world.Orbit(total*y/(x+y),total*x/(x+y),T,e),kind)[0]
        y = projected(b.AXES)
        bounds = list(map(projected,b.double_endpoints()))
        ok = min(bounds)<=hi and max(bounds)>=lo
    elif case=="j2222-structured-radiation":
        d = row["source_inputs"]
        def witness(j):
            def pick(key,t):
                x,w = map(float,d[key])
                return x+2*t*w
            u = r.binaries.eclipses.T_SUN
            orbit = r.world.Orbit(pick("wd_mass_solar",j)*u,pick("pulsar_mass_solar",j)*u,
                         pick("days",-j)*r.binaries.DAY,pick("eccentricity",j))
            return rate(orbit,kind)[0]*1.e15
        y = witness(0)
        bounds = [witness(1),witness(-1)]
        ok = bounds[0]<=hi and bounds[1]>=lo and lo<=y<=hi
    else:
        raise ValueError(case)
    return [y]*len(row["comparison"]["points"]),ok,dict(band=[lo,hi],endpoints=bounds)


def variants(part):
    if len(r.simulator.CASES)!=261:
        raise ArithmeticError("supplement is absent")
    prep,g = part.split(".")
    return {k:{case:r.one(prep,case,lambda c,z:read(c,z,k)) for case in ed.GROUPS[g]} for k in KINDS}


def run(part):
    if part=="field":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_field")
        result = unittest.TextTestRunner().run(suite)
        return dict(ok=result.wasSuccessful(),tests=result.testsRun,
                    exact={k:str(v) for k,v in {**field.calibrate(),**field.moments()}.items()})
    if part.split(".")[-1] not in GROUPS:
        return ed.run(part)
    with tempfile.TemporaryDirectory(dir=work()) as folder:
        root = Path(folder)
        ed.assemble(root)
        code = ("import sys,json; from synthesis.consolidation.world.reaction.replay import variants;"
                "print(json.dumps(variants(sys.argv[1]),allow_nan=False))")
        p = subprocess.run([sys.executable,"-B","-c",code,part],cwd=root,text=True,
                           env=dict(os.environ,PYTHONPATH=""),capture_output=True)
        if p.returncode:
            raise RuntimeError(p.stderr[-2000:])
        return json.loads(p.stdout)


def score():
    data,ids = s.collect("world-source-run",GRID,lambda z:z["sources"]==SOURCES)
    check = data.pop(("field",))["row"]
    flags = [] if check["ok"] else ["field"]
    old = r.archive("edition")
    output = {}
    for kind in KINDS:
        subset = {key:dict(row=v["row"][kind]) if key[0].split(".")[-1] in GROUPS else v
                  for key,v in data.items()}
        q = ed.reduce_grid(subset,ids)
        if (q["regressions"] or q["review"]["remaining"] or q["review"]["counts"]!=old["review"]["counts"]
                or q["readings"].keys()!=old["readings"].keys()):
            flags.append(kind+" selection")
        deviations = {}
        for case,z in q["readings"].items():
            o = old["readings"][case]
            if any(z[k]!=o[k] for k in z if k not in ("points","details")):
                flags.append(kind+" status "+case)
            for x,y in zip(z["points"],o["points"],strict=True):
                if any(x[k]!=y[k] for k in x if k not in ("reduced","reduced_minus_observed")):
                    flags.append(kind+" reference "+case)
                diff = abs(x["reduced"]-y["reduced"])
                if diff:
                    deviations[case] = max(diff,deviations.get(case,0))
                if (case not in CHANGED or kind=="stored") and diff>1.e-6:
                    flags.append(kind+" prediction "+case)
        output[kind] = dict(review=q["review"],preparations=q["preparations"],tests=q["tests"],
                statuses=q["statuses"],deviations=deviations,
                replacements={k:q["readings"][k] for k in sorted(CHANGED)})
    return dict(sources=SOURCES,inputs=ids,flags=flags,field=check,results=output)


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        z = run(part)
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=z))
        verdict("gap" if part=="field" and not z["ok"] else "diagnostic")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
