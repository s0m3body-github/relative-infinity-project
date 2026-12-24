"""Paired boundary, metrology and resolution trials at fixed experimental criteria."""
from dataclasses import replace
from itertools import product
import json
from pathlib import Path
import sys
import unittest
from gravity.rotating_source import survey
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import boundary,rotor,pendulum,trial

HERE = Path(__file__).parent
FILES = ("boundary.md","boundary.py","test_boundary.py","repeat.py","laboratory_results.json")
SOURCES = trial.SOURCES|{k:sha(HERE/k) for k in FILES}
SPREADS = tuple(k for k in rotor.nominal().__dataclass_fields__ if k!="G")
METHODS = ("primary","short","long","three","cubic","turn","shift","refine","axis","prior","controls")
GRID = dict(part=["tests",*(f"{exp}-{p}-{m}" for exp,p,m in product(trial.PITCH,range(3),METHODS)),
                  *(f"survey-{k}-{s}" for k,s in product((*SPREADS,"joint"),("lo","hi")))])


def run(part):
    if part=="tests":
        z = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromName(__package__+".test_boundary"))
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    name,p,m = part.split("-")
    if name=="survey":
        s = survey.survey_limits()[int(m=="hi")]
        if p!="joint":
            s = replace(rotor.nominal(),**{p:getattr(s,p)})
        return trial.peaks(rotor.measure(boundary.isolated(256),trial.PITCH["wheel"][-1],5,s=s))
    pitch = trial.PITCH[name][int(p)]
    n = {"short":192,"long":320}.get(m,256)
    frame = m if m in ("turn","shift") else "base"
    kind = m if m in ("axis","prior") else "common"
    args = (boundary.isolated(n,kind,3 if m=="three" else 6,4 if m=="cubic" else 8),pitch,5,frame)
    if name=="wheel":
        if m=="controls":
            return {k:rotor.measure(*args,shape=k) for k in ("smallslug","smallmirror","centres")}
        if m=="refine":
            return rotor.measure(*args,n=9,phases=144,torque=True)
        return rotor.measure(*args,torque=True)
    if m=="controls":
        return {s:pendulum.measure(*args,profile=s) for s in ("printed","radius","centre")}|{
               s:pendulum.measure(*args,shape=s) for s in ("half","ball","housing")}
    if m=="refine":
        return pendulum.measure(*args,n=8,phases=192)
    return pendulum.measure(*args)


def decisions(v):
    return [k for k,q in rotor.readings(v).items() if not q["passed"]]


def score():
    data,ids = collect("world-isolated-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    old = json.loads((HERE/"laboratory_results.json").read_bytes())
    ref = old["reference"]
    trend,changes,geometry,failed = {},{},{},{}
    for p in range(3):
        q = rows[f"wheel-{p}-primary"]
        lead = rows[f"swing-{p}-primary"]
        trend[str(p)] = dict(lead=pendulum.reading(lead),wheel={})
        for h,x in q.items():
            refpeak = ref["wheel"][h]["direct"]
            before = old["grid"][f"wheel-{p}-288-5-base-common"][h]
            trend[str(p)]["wheel"][h] = dict(peak=x["peak"],error=x["peak"]-refpeak,
                 old_error=before["peak"]-refpeak,torque=x["relative_torque"],
                 previous_torque=before["relative_torque"],reverse=x["reverse_error"])
            if p==2 and (abs(x["peak"]-refpeak)>=abs(before["peak"]-refpeak)
                         or x["relative_torque"]>=before["relative_torque"]):
                flags.append(f"boundary-{h}")
        for m in METHODS:
            if m=="controls":
                continue
            w,r = rows[f"wheel-{p}-{m}"],rows[f"swing-{p}-{m}"]
            key = f"{p}-{m}"
            changes[key] = {h:y["peak"]-q[h]["peak"] for h,y in w.items()}|dict(lead=r-lead)
            misses = decisions(trial.peaks(w))
            if not pendulum.reading(r)["passed"]:
                misses.append("lead")
            if misses:
                failed[key] = misses
            if p==2 and m=="primary" and misses:
                flags.append(misses)
    base = trial.peaks(rows["wheel-2-primary"])
    for k,v in rows.items():
        if k.startswith("survey-"):
            geometry[k] = dict(shift={h:x-base[h] for h,x in v.items()},failed=decisions(v))
    common = {h:v*pendulum.g.G/float(rotor.nominal().G) for h,v in base.items()}
    wheel = dict(full=rotor.readings(base),common_G=rotor.readings(common))
    wheel.update({k:rotor.readings(trial.peaks(q)) for k,q in rows["wheel-2-controls"].items()})
    lead = {k:pendulum.reading(q) for k,q in rows["swing-2-controls"].items()}
    lead["full"] = pendulum.reading(rows["swing-2-primary"])
    geometry_failures = [k for k,v in geometry.items() if v["failed"]]
    return dict(inputs=ids,sources=SOURCES,grid=rows,tests=tests,flags=flags,trend=trend,
                changes=changes,failed=failed,geometry=geometry,geometry_failures=geometry_failures,
                wheel=wheel,lead=lead,control_failures={k:[i for i,z in q.items() if not z["passed"]]
                                                      for k,q in wheel.items()})


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        z = run(part)
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=z))
        verdict("gap" if part=="tests" and not z["ok"] else "diagnostic")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
