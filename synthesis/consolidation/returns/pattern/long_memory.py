"""Reuse fixed-receiver traces. No trajectory selection or future particle labels."""
import sys
import numpy as np
from rip_queue.science import evidence, verdict
from rip_queue.study_inputs import load
from ...shear.summarize import collect
from .review import read
from . import outgoing as o,information as info

TIMES = (200,400,600,800)
EPS = (.1,.5,1.,2.,5.,10.)


def compare(y,linear,delta=0.):
    out = {}
    for j,t in enumerate(TIMES):
        point = y[:,j:j+1]
        whole = y[:,:j+1]
        row = dict(minimax=float(np.ptp(point)*.5),early_pair=float(abs(y[0,j]-y[len(y)//2,j])*.5),
                   scalar=[info.cover(point,e) for e in EPS],sequence=[info.cover(whole,e) for e in EPS],
                   one_pp_sensitivity=info.cover(whole,1.,delta)["bits"])
        if linear:
            row["harmonic"] = [info.harmonic(point[:,0],e) for e in EPS]
        out[str(t)] = row
    return out


def early():
    grid = dict(o.GRID,separation=["12"],phase=["0","8","16","24"])
    source = o.archive()
    rows,hashes = collect("recurring-outgoing-run",grid,
        lambda r:r["inputs"]==source and tuple(a["t"] for a in r["frames"])==TIMES)
    inputs = read("outgoing-jobs")["studies"][0]
    if set(hashes)!=set(inputs["inputs"][:60]):
        raise ArithmeticError("changed first four phase groups")
    groups,flags = {},[]
    for law in o.LAWS:
        trials = []
        for n in grid["resolution"]:
            wave = [rows["12",j,law,n] for j in grid["phase"]]
            y = np.array([[100*f["fraction"] for f in r["frames"]] for r in wave])
            if any(abs(f["integrals"]["Q"]-2.4)>1.e-7 or f["edge"]>1.e-7 for r in wave for f in r["frames"]):
                flags.append([law,n])
            trials.append(y)
        diff = float(abs(trials[-1]-trials[-2]).max())
        groups[law] = dict(values=[v.tolist() for v in trials],step=diff,
            metrics=[compare(v,law=="linear",diff) for v in trials])
    return dict(inputs=hashes,phase=grid["phase"],resolution=grid["resolution"],
                times=TIMES,epsilon=EPS,flags=flags,groups=groups)


def full():
    studies = read("outgoing-jobs")["studies"][:3]
    required = {s["score"]:dict(recipe=s["recipe"],revision=s["revision"],parameters=s["parameters"],
                    count=s["total"]-1,after=s["inputs"]) for s in studies}
    required["c282b6fa610c42edbdd1c35fc784ab0f"] = dict(recipe="recurring-memory-score",
                revision="a19ff09f468b669bac770e1a76eb17aec09d5af1",parameters={},count=468)
    data,hashes = load(required)
    short = data["c282b6fa610c42edbdd1c35fc784ab0f"]["summary.json"]
    groups,replay,flags = {},{},[]
    for study in studies:
        r = data[study["score"]]["summary.json"]
        if r["archive"]!=o.archive():
            raise ValueError("unmatched dynamics")
        sep = r["separation"]
        if r["flags"]:
            flags.append([sep,r["flags"]])
        for law in o.LAWS:
            y = 100*np.array([r["groups"][law+"/"+str(j)]["central"] for j in range(32)])
            groups[sep+"/"+law] = dict(values=y.tolist(),metrics=compare(y,law=="linear"))
            if sep=="12" and law in ("0","1","linear"):
                match = short["groups"]["3/"+law]["table"]
                back = {v["phases"][0]:v["values"][-1][1] for v in match if v["phases"][0]==v["phases"][1]}
                replay[law] = [float(y[j,0]-back[j]) for j in range(32)]
                if max(map(abs,replay[law]))>1.e-6:
                    flags.append([law,"200 replay"])
    return dict(inputs=hashes,groups=groups,times=TIMES,epsilon=EPS,flags=flags,
                short_flags=short["flags"],replay=replay)


if __name__=="__main__":
    evidence("summary",early() if sys.argv[1]=="early" else full())
    verdict("diagnostic")
