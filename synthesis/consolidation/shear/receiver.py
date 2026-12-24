"""An Earth current and three station delays from one kinetic coefficient."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.relativity.transfer import arrival as a
from synthesis.relativity.motion import rotation
from .summarize import collect

PRIOR = Path(__file__).with_name("arrival.json")
OLD = json.loads(PRIOR.read_text())
GRID = dict(block=[str(i) for i in range(81)])
SLOW = [1+i*12.e-6 for i in range(-202,203)]


def archive():
    return dict(scan=sha(PRIOR),**{m.__name__:sha(Path(m.__file__)) for m in
                    (a,rotation,rotation.recoil)},receiver=sha(Path(__file__)))


def earth():
    data = rotation.earth()
    lo,hi = data["common"]
    return dict(**data,s=[1/hi**.5,1/lo**.5])


def score(data,s):
    if s<=0:
        raise ValueError("singular angular response")
    out = {}
    for case,item in data["records"].items():
        y = item["hajduch"]/s**2
        diff = y-item["observed"]
        out[case] = dict(prediction=y,residual=diff,inside=abs(diff)<=item["tolerance"])
    return out


def coarse(data):
    out = {}
    for law,rows in OLD["profiles"].items():
        def accepted(i,kind):
            return all(any(lo<=i/200<=hi for lo,hi in v[kind]) for v in rows.values())
        every = [i for i in a.STEPS if accepted(i,"sample_all")]
        def ok(i):
            return i>0 and all(r["inside"] for r in score(data,i/200).values())
        out[law] = dict(every=a.ranges(every),nominal=a.ranges(i for i in a.STEPS if accepted(i,"accepted")),
                        linked=a.ranges(i for i in every if ok(i)),
                        zero=[row["distances"][0] for row in rows.values()])
    return out


def trial(z,s):
    results = {}
    for law,baseline in OLD["reference"].items():
        y = a.project(z,s,law)
        bands = {}
        for n in a.DIVISIONS:
            row = a.score(y,n,a.calibration())
            ref = baseline[str(n)]
            if (abs(row["threshold"]-ref["threshold"])>1e-10 or
                 (s==1 and abs(row["squared_distance"]-ref["squared_distance"])>1.e-7)):
                raise ArithmeticError("different receiver or pooled null")
            sample = row["sensitivity"]
            bands[str(n)] = dict(d2=row["squared_distance"],threshold=row["threshold"],
                signed=row["observed_minus_forecast_by_band"],sample=sample,
                every=sample["n"]==sample["passed"]==1089)
        results[law] = dict(bands=bands,every=all(v["every"] for v in bands.values()))
    return results


def run(block):
    z = a.load()
    data = earth()
    start = int(block)*5
    readings = [dict(s=s,spin=score(data,s),waves=trial(z,s)) for s in SLOW[start:start+5]]
    return dict(parameters=dict(block=block),inputs=archive(),earth=data,readings=readings)


def windows(rows,test):
    out = []
    last = -2
    for i,r in enumerate(rows):
        if test(r):
            if last!=i-1:
                out.append([r["s"],r["s"]])
            out[-1][1] = r["s"]
            last = i
    return out


def comparison():
    inputs,data = archive(),earth()
    rows,hashes = collect("shear-observe",GRID,lambda r:r["inputs"]==inputs and r["earth"]==data)
    records = [r for key in GRID["block"] for r in rows[key,]["readings"]]
    if [r["s"] for r in records]!=SLOW:
        raise ValueError("changed delay samples")
    def spin(r):
        return all(x["inside"] for x in r["spin"].values())
    def wave(r):
        return all(x["every"] for x in r["waves"].values())
    bound = data["s"]
    if any((bound[0]<=r["s"]<=bound[1])!=spin(r) for r in records):
        raise ArithmeticError("inconsistent signed limits")
    flags = []
    if not (SLOW[0]<bound[0]<bound[1]<SLOW[-1]):
        flags.append("incomplete fine window")
    if not all(wave(r) for r in records if spin(r)):
        flags.append("additional wave veto")
    return dict(inputs=hashes,archive=inputs,flags=flags,earth=data,coarse=coarse(data),
                fine=dict(angular=windows(records,spin),wave=windows(records,wave),
                          linked=windows(records,lambda r:spin(r) and wave(r))),
                max_fraction_of_cut=max(b["sample"]["range"][1]/b["threshold"]
                    for r in records if spin(r) for mode in r["waves"].values() for b in mode["bands"].values()),
                reference=records[SLOW.index(1.)])


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",run(sys.argv[1]))
    else:
        evidence("summary",comparison())
    verdict("diagnostic")
