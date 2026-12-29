"""Use unconverted native tick ranges and re-evaluate both flash conventions."""
import numpy as np
from .trials import read
from .gate import records


def convert(lowest, per_second):
    if lowest>=.01:
        return 1.4/4000,False
    return 1.4*(.02 if per_second else 1.),True


def decide(block,trim):
    cutoff = sum(map(len,block))/len(block)+40
    used = before = after = 0
    for times in block:
        if trim and len(times)>cutoff:
            continue
        before += any(1500<=t<4500 for t in times)
        after += any(5500<=t<8500 for t in times)
        used += 1
    return used,before,after


def challenge(path,root):
    original = records(path,root)
    if original["kind"]=="old":
        return dict(affected=False,reports=[original]*4)
    data = read(path,root,["ResponseParams"])["ResponseParams"]
    chunks = [data] if isinstance(data,dict) else list(data)
    smallest = min(float(d["flashStrength"]) for d in chunks)
    reports = []
    for trim in (True,False):
        for rate in (False,True):
            multiplier,affected = convert(smallest,rate)
            levels = []
            removed = 0
            for d in chunks:
                block = [np.ravel(v) for v in np.atleast_1d(d["spikeTimes"])]
                votes = decide(block,trim)
                removed += len(block)-votes[0]
                v = float(d["flashStrength"])
                if votes[0]>=20 and v>=0:
                    levels.append((v*multiplier,*votes))
            reports.append(dict(original,levels=sorted(levels),removed=removed,
                                skipped=len(chunks)-len(levels)))
    if reports[0]!=original:
        raise ArithmeticError("native clock comparison")
    return dict(affected=affected,reports=reports)
