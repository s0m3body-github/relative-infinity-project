"""Refinement, interruption and fixed transfer rules. No result-dependent fitting."""
import itertools
import json
from pathlib import Path
import sys
import rip_queue
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import maps, store, storecheck
from .. import two
from ..tube import study, transfer
from .... import pump


def inputs(drive,level,pause):
    if pause!="observed":
        return float(drive),float(pause),maps.grid(level),1,(30.,30.)
    q = study.config(level)
    cfg = dict(n=q["n"], r=q["radius"], per=q["per_ms"], limit=q["limit"], keep=q["keep"])
    if drive in transfer.DEPTHS:
        return 50.,0.,cfg,6,transfer.DEPTHS[drive]
    return float(drive),0.,cfg,2,(30.,30.)


def run(drive,level,pause,arm):
    ms,wait,cfg,cycles,depths = inputs(drive,level,pause)
    q = store.run(ms,wait,arm,cfg,cycles=cycles,depths=depths)
    return dict(q,drive=drive,level=level,pause=pause,cfg=cfg)


def measured(drive, value):
    if drive in transfer.DEPTHS:
        return pump.score(drive,value)
    point = two.point(drive)
    z = (value-point["mean"])/point["sigma"]
    return dict(observed=point["mean"],width=point["sigma"],predicted=value,
                signed=value-point["mean"],z=z,within_two=bool(abs(z)<=2))


def reduce_one(drive,pause,group):
    field = "slope" if drive in transfer.DEPTHS else "image"
    out = {}
    for method in store.METHODS:
        rows = {k:v[method] for k,v in group.items()}
        y = {k:float(v[field]) for k,v in rows.items()}
        noises = [val for k,val in y.items() if k.startswith("noise")]
        if noises:
            y["phase_mean"] = float(np.mean(noises))
        record = dict(signals=y,energy_bound=max(abs(v["energy_residual"]) for v in rows.values()),
            impulse_bound=max(abs(v["impulse_residual"]) for v in rows.values()),
            action_error=max(v["norm_error"] for v in rows.values()),
            noise_span=[min(noises),max(noises)] if noises else None)
        if "store" in rows:
            record["balance"] = {k:rows["store"][k] for k in ("stored","first_return",
                "work","pulse_work","impulse","dP","dE","store_momentum","store_energy",
                "energy_residual","impulse_residual","hold_energy_error")}
        if "flip" in rows:
            record["flip_minus_store"] = y["flip"]-y["store"]
            record["return_contrast"] = rows["flip"]["first_return"]-rows["store"]["first_return"]
        if "quarter" in rows:
            record["quarter_difference"] = y["quarter"]-y["reverseTag"]
        if "bare" in rows:
            record["store_minus_bare"] = y["store"]-y["bare"]
            record["noise_minus_bare"] = y["phase_mean"]-y["bare"]
        if pause=="observed":
            record["observations"] = {k:measured(drive,v) for k,v in y.items()
                                      if k in ("phase_mean","store","bare")}
        out[method] = record
    return out


def score(name):
    packets, hashes = parents(name)
    plan = json.loads((Path(rip_queue.__file__).parent/"studies"/(name+".json")).read_text())
    axes = plan["stages"][0]["grid"]
    keys = ("drive","level","pause","arm")
    data = {}
    for p,files in packets:
        q = files["return.json"]
        key = tuple(p[k] for k in keys)
        ms,wait,cfg,cycles,depths = inputs(*key[:3])
        if (key in data or any(p[k]!=q[k] for k in keys) or cfg!=q["cfg"] or
                q["depths"]!=list(depths) or q["cycles"]!=cycles or
                abs(q["elapsed"]-cycles*(ms+wait))>1.e-7 or q["angle"]!=store.THETA
                or abs(q["store_energy"]-store.STORE_E)>1.e-9):
            raise ValueError("unmatched return trial")
        data[key] = q
    if set(data)!=set(itertools.product(*(axes[k] for k in keys))):
        raise ValueError("missing return control")
    rows = {}
    for d,l,w in itertools.product(*(axes[k] for k in keys[:3])):
        group = {k:data[d,l,w,k] for k in axes["arm"]}
        rows.setdefault(d,{}).setdefault(l,{})[w] = reduce_one(d,w,group)
    return dict(rows=rows,inputs=hashes,angle=store.THETA,store_energy=store.STORE_E)


if __name__=="__main__":
    mode,*args=sys.argv[1:]
    if mode=="trial":
        evidence("return",run(*args))
    else:
        storecheck.checks()
        evidence("summary",score(*args))
    verdict("diagnostic")
