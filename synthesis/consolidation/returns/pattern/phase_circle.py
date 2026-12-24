"""Bound the full continuous phase circle for a sequence of linear grid observations."""
from pathlib import Path
import math
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from .review import read,HERE
from . import information as info

COUNT = 1024
EPSILON = 1.
PAD = 1.e-8


def certify(coeff):
    c,a,b = np.array(coeff).T
    t = np.arange(COUNT)*2*np.pi/COUNT
    y = c+np.outer(np.cos(t),a)+np.outer(np.sin(t),b)
    # Choose the closest sample. Every detector moves at most this far from it.
    delta = 2*np.hypot(a,b).max()*np.sin(np.pi/(2*COUNT))
    witness = info.cover(y,EPSILON,delta+PAD)
    # The lower witness only needs sample points. No sampling margin is needed.
    point = info.cover(y,EPSILON+PAD)
    packing = point["packing"]
    lower = max(len(packing),math.ceil(float(np.hypot(a,b).max())/(EPSILON+PAD)))
    worst = max(.5*np.ptp(y[group],axis=0).max() for group in witness["partition"])
    upper = len(witness["partition"])
    dist = min(abs(y[i]-y[j]).max() for k,i in enumerate(packing) for j in packing[:k])
    if not (dist>2*EPSILON+PAD and worst+delta<=EPSILON-PAD and lower<=upper):
        raise ArithmeticError("invalid packing or cover")
    return dict(classes=[lower,upper],bits=[info.bits(lower),info.bits(upper)],
                min_separation=float(dist),radius=float(worst),delta=float(delta),
                maximum_error=float(worst+delta),packing=packing,partition=witness["partition"])


def evaluate():
    data = read("first-memory")
    if data["flags"]:
        raise ArithmeticError("input flags")
    grid = {}
    for n,trial in zip(data["resolution"],data["groups"]["linear"]["metrics"],strict=True):
        coeff = []
        snapshots = {}
        for t in data["times"]:
            ref = trial[str(t)]["harmonic"][data["epsilon"].index(EPSILON)]
            if ref["residual"]>PAD:
                raise ArithmeticError("linear replay")
            coeff.append(ref["coefficients"])
            series = certify(coeff)
            if len(coeff)==1 and not series["classes"][0]<=ref["classes"]<=series["classes"][1]:
                raise ArithmeticError("disagreement with exact interval")
            snapshots[str(t)] = dict(single=ref,history=series)
        grid[n] = snapshots
    return dict(inputs=sha(HERE/"first-memory.json"),code=sha(Path(__file__)),grid=grid,
                samples=COUNT,epsilon=EPSILON,pad=PAD)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
