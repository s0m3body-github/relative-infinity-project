"""Observed phases near tungsten and a shared geometry check for the wheel."""
from dataclasses import replace
from itertools import product
import json
from math import hypot
from pathlib import Path
import sys
import unittest
from gravity.rotating_source.model import certify,nominal
from gravity.rotating_source import survey
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import potential as v,trial,rotor,repeat
from .potential import phase,records

HERE = Path(__file__).parent
FILES = ("phase_protocol.md","potential.py","test_phase.py","closer.py","isolated_results.json")
SOURCES = repeat.SOURCES|{k:sha(HERE/k) for k in FILES}|{
    k:sha(phase.HERE/k) for k in ("records.py","phase.py","fig2.csv","reference.csv")}
PITCH = (8,4,2,1)
METHODS = ("nominal","axis","prior","short","turn","shift","volume","time","overlap","drift","gradient")
GRID = dict(part=["tests","standard","timing","clock","baseline","geometry-nominal-mid",
                 *(f"geometry-{k}-{s}" for k,s in product((*repeat.SPREADS,"joint"),("lo","hi"))),
                 *(f"atoms-{h}-{shape}-{m}" for h,shape,m in product(PITCH,v.SHAPES,METHODS)
                   if shape=="full" or m=="nominal" or (h==1 and m in ("volume","time")))])


def checks(part):
    mods = {"tests":tuple(__package__+".test_"+k for k in ("phase","field","boundary")),
            "timing":("simulator.test_stanford_timing",),
            "clock":("simulator.test_log_exchange_parity","simulator.test_clock_and_fall")}
    result = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(mods[part]))
    return dict(ok=result.wasSuccessful(),tests=result.testsRun)


def old_records():
    from simulator.evidence import evaluate
    cases = ["stanford-ring-"+prefix+s for prefix,s in product(("","bragg-"),("wide","narrow","beyond"))]
    out = {}
    for case in (*cases,"stanford-path-population"):
        q, = evaluate("ideal",case)
        out[case] = dict(candidate=q["status"],standard=q["standard"]["status"],criterion=q["criterion"],
                         readings=q["comparison"]["points"])
    return dict(cases=out,common=records.bragg_narrow()["common_transverse_position"])


def run(part):
    if part in ("tests","timing","clock"):
        return checks(part)
    if part=="baseline":
        return old_records()
    if part=="standard":
        return dict(nominal=records.calibrated_settings(),drift=records.calibrated_settings(phase.INCOMING_DRIFT),
                    runs=[r._asdict() for r in phase.readings()])
    if part.startswith("geometry-"):
        _,key,side = part.split("-")
        s = nominal()
        if key!="nominal":
            alt = survey.survey_limits()[int(side=="hi")]
            s = alt if key=="joint" else replace(s,**{key:getattr(alt,key)})
        return {str(h):list(map(float,certify(h,14,survey=s).full)) for h in (2,3)}
    _,h,shape,m = part.split("-")
    pitch = int(h)/1000
    f = v.kernel(192 if m=="short" else 256,m if m in ("axis","prior") else "common")
    u = v.pencil(f,pitch,shape,9 if m=="volume" else 6,
                 m if m in ("turn","shift") else "base",65 if m=="overlap" else 84)
    return v.predict(u,512 if m=="time" else 128,
                     phase.INCOMING_DRIFT if m=="drift" else phase.BRAGG_DRIFT,
                     5.e-6 if m=="gradient" else 1.e-5)


def compare(values,standard,nominal):
    records_out,shared = [],[]
    bad,frozen,refbad = [],[],[]
    for x,s,t in zip(values,standard,nominal,strict=True):
        if (x["channel"],x["height"])!=(s["channel"],s["height"]):
            raise ValueError("unmatched phase setting")
        j = f'{s["channel"]} {s["height"]:.9f}'
        y,sd = s["observed"],s["se"]
        pos = records.POSITION_SE*hypot(*x["gradient"])
        error = x["value"]-y
        pull = error/hypot(sd,pos)
        fixed = error/hypot(sd,records.POSITION_SE*hypot(*t["gradient"]))
        ref = (s["reference"]-y)/hypot(sd,s["reference_position_se"])
        for dst,z in ((bad,pull),(frozen,fixed),(refbad,ref)):
            if abs(z)>2:
                dst.append(j)
        records_out.append(dict(x,observed=y,se=sd,residual=error,position=pos,pull=pull,
                                full_position_pull=fixed,reference=s["reference"],reference_pull=ref,
                                reference_residual=s["reference"]-y,old=s["local"],
                                old_difference=x["value"]-s["local"]))
        if s["channel"]!="beyond":
            shared.append(dict(s,local=x["value"],gradient=x["gradient"]))
    return dict(failures=bad,frozen=frozen,reference=refbad,rows=records_out,
                shared=records.shared_position_chi2(shared),
                max_old_change=max(abs(y["old_difference"]) for y in records_out))


def geometry(data):
    first = json.loads((HERE/"isolated_results.json").read_bytes())["grid"]
    out = {}
    for k,bands in data.items():
        key = k.replace("geometry-","survey-")
        x = first[key] if key in first else trial.peaks(first["wheel-2-primary"])
        endpoints = [rotor.readings({h:v[j] for h,v in bands.items()}) for j in (0,1)]
        measured = rotor.readings(x)
        failures = [i for i,z in measured.items() if not z["passed"]]
        std = [[i for i,z in q.items() if not z["passed"]] for q in endpoints]
        tag = "pair 1 3f"
        out[k] = dict(bands=bands,local=x,miss=failures,standard_miss=std,
                      primary=measured[tag],primary_endpoints=[q[tag] for q in endpoints],
                      inside=all(v[0]<=x[h]<=v[1] for h,v in bands.items()))
    return out


def score():
    data,ids = collect("world-closer-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    checks = {k:rows.pop(k) for k in ("tests","clock","timing")}
    flags = [k for k,z in checks.items() if not z["ok"]]
    standard,old = rows.pop("standard"),rows.pop("baseline")
    surveys = geometry({k:z for k,z in rows.items() if k.startswith("geometry-")})
    nominal = rows["atoms-1-full-nominal"]
    runs = {}
    for k,z in rows.items():
        if not k.startswith("atoms-"):
            continue
        drift = k.endswith("-drift")
        runs[k] = compare(z,standard["drift" if drift else "nominal"],
                          rows["atoms-1-full-drift"] if drift else nominal)
    summaries = {k:{i:z[i] for i in ("failures","frozen","reference","max_old_change","shared")}
                 for k,z in runs.items()}
    for k,v in surveys.items():
        if v["standard_miss"]!=[v["miss"],v["miss"]] or not v["inside"]:
            flags.append(k)
    nominal_bad = summaries["atoms-1-full-nominal"]["failures"]
    expected = [f'{s["channel"]} {s["height"]:.9f}' for s in standard["nominal"]
                if abs(s["local"]-s["observed"])>2*hypot(s["se"],s["local_position_se"])]
    if nominal_bad!=expected:
        flags.append("changed-registered-decisions")
    return dict(sources=SOURCES,inputs=ids,flags=flags,checks=checks,surveys=surveys,
                standard=standard,old=old,grid=runs,summary=summaries)


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        z = run(part)
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=z))
        verdict("gap" if not isinstance(z,list) and not z.get("ok",True) else "diagnostic")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
