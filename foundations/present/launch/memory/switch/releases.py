"""Preserve original flights, station and work store. Inspect calibration only here."""
from functools import lru_cache
import json
from pathlib import Path

import numpy as np

D=Path(__file__).parent
ORIGIN=D.parent
ARCHIVE=[ORIGIN/f for f in ("work.json","twins.json","memory.json","audit.json")]


@lru_cache(maxsize=4)
def archive(name):
    return json.loads((ORIGIN/(name+".json")).read_text())["results"]


def matrix(name):
    weights=archive("work")["training"]["weights"]
    if name in weights:
        return np.array(weights[name])/2048
    if name=="null":
        return np.zeros((16,16))
    a=matrix("full")
    turn=(-1)**np.arange(16)
    r=turn[:,None]*a*turn[None,:]
    return {"even":(a+r)/2,"odd":(a-r)/2,"reversed":r}[name]


def pairs(group):
    if group=="reserved":
        src=archive("work")
        return {k:src[k]["flight"] for k in src if "flight" in src[k]}
    if group=="mesh":
        src=archive("audit")
        data={k:v["flight"] for k,v in src.items() if "flight" in v}
        for a in (-75,-45,45,75):
            data[f"64_{a}"]=archive("work")[f"851_{a}"]["flight"]
        return data
    folders=("known","quiet","reset","training")
    if group not in (*folders,"previous","extra"):
        raise ValueError(group)
    src=archive("memory" if group in folders else "twins")
    return {k:src[k]["states"] if group in folders else src[k]["flight"]["states"]
            for k in archive("work")[group]["records"]}


def inputs(group):
    d=pairs(group)
    keys=sorted(d)
    states=[s for k in keys for s in d[k]]
    return keys,np.array([s["release"] for s in states])*1e5,np.array(
        [s["reservoir"] for s in states])*1e10


def counts(labels):
    correct=np.arange(len(labels))%2
    return [int(np.sum(labels==correct)),int(np.sum(labels<0))]


def original(x,a):
    return .5*np.sum(x*(x@a),axis=1)
