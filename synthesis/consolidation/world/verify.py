"""Private export verification and an additional fixed-state simplification."""
import csv
from fractions import Fraction as F
import io
import json
from pathlib import Path
import sys
from itertools import product

from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import readings as r, pack

HERE = r.HERE
PARTS = ("preview","public","load")
SOURCES = {k:sha(HERE/k) for k in ("edition.json","support.json","base.json","public.json","preview.md",
                                   "model.md","pack.py","replay_world.py","verify.py")}


def linked():
    # Keep one pre-existing velocity-linked optical input and one fixed spin.
    records = r.archive("edition")["readings"]
    load,structure,overlap = [records["j0651-"+k+"-radiation"]["details"]
                              for k in ("load","structured","overlap")]
    a,h = [v["samples"][1] for v in (structure,overlap)]
    if (a["input"]!=h["input"] or a["spin"]!=h["spin"] or a["spin"]!=1 or
        not load["band"]==structure["band"]==overlap["band"]):
        raise ValueError("unmatched optical calibration")
    state = a["input"]+[84.4]
    m = r.circular.m
    I = r.crossing.I
    z = m.h.a.unrestricted(state)
    if not F("616.899999")<z["k1"].low<=z["k1"].high<F("616.900001"):
        raise ValueError("lost velocity link")
    if any(abs(x-centre)>width+1.e-14 for x,(centre,width) in zip(state[:4],r.circular.r.c.BROWN,strict=True)):
        raise ValueError("outside one-error calibration")
    A,B = m.t.feedback(*[z[k] for k in ("m1","m2","r1","r2")])
    limits = [[min(v),max(v)] for v in zip(*(q["inertia"] for q in (load,structure,overlap)),strict=True)]
    first,second = [I(F(lo),F(hi)) for lo,hi in limits]
    full = z["reference"]/(1-first*A-second*B)
    lo,hi = map(F,load["band"])
    if not lo<full.low<=full.high<hi:
        raise ArithmeticError("inertia alters the decision")
    corners = [r.circular.reduced(state,1,pair) for pair in product(*limits)]
    if abs(min(corners)-float(full.low))>1.e-10 or abs(max(corners)-float(full.high))>1.e-10:
        raise ArithmeticError("direct work mismatch")
    return dict(state=state,spin=1,velocity=[float(z["k1"].low),float(z["k1"].high)],
                load=limits,interval=[float(full.low),float(full.high)],corners=corners,survey=load["band"],
                dyadic96=[full.a,full.b])


def check_public():
    public,match = pack.public_files()
    base = r.archive("base")
    scores = r.archive("edition")
    if (match["changed"] or base["changed"] or base["base_sha256"]!=scores["edition"] or
        base["commit"]!=match["commit"] or not base["tests"].endswith("OK\n")):
        raise ValueError("inconsistent public snapshot")
    table = list(csv.DictReader(io.StringIO(public["simulator/measurement-results.csv"].decode())))
    out = {}
    for prep in scores["preparations"]:
        rows = {z["case"]:z for z in table if z["preparation"]==prep}
        if len(rows)!=261:
            raise ValueError("public register")
        checked = set()
        for case,z in scores["readings"].items():
            for name,old in [(case,z),*z["aliases"].items()]:
                source = rows[name]
                expected = (source["hajduch_verdict"],source["reference_verdict"],int(source["records"]))
                actual = (old.get("previous",old.get("status")),old.get("standard","PASS"),len(old["points"]))
                if actual!=expected or source["criterion"]!=old["criterion"]:
                    raise ValueError((name,expected,actual,source["criterion"],old["criterion"]))
                checked.add(name)
            for p in z["points"]:
                if p["reduced"]-p["observed"]!=p["reduced_minus_observed"]:
                    raise ArithmeticError("residual")
        if not {z[0] for z in scores["review"]["shared"]}<=checked:
            raise ArithmeticError("lost coverage")
        out[prep] = dict(checked=len(checked),public=len(rows))
    return dict(**match,results=out)


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        run = dict(preview=pack.bundle,public=check_public,load=linked)[part]
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=run()))
    else:
        data,ids = r.collect("world-verify-run",dict(part=PARTS),lambda z:z["sources"]==SOURCES)
        results = {k:v["row"] for (k,),v in data.items()}
        del results["preview"]["zip_base64"]
        evidence("summary",dict(sources=SOURCES,inputs=ids,**results))
    verdict("diagnostic")
