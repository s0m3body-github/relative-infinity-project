"""Diagnose the apparent confidence effect without relabelling a single target."""
from itertools import product
from collections import Counter
import numpy as np
from . import judgment as j

MODES = ("main", "constant", "mean", "center", "balanced", "residual", "trim")
PARTS = [s+"-"+m for s in j.NAMES for m in
         ["audit", *[f"{a}{p}" for a,p in product(MODES,(1,4,16))]]]


def features(pair, mode):
    x, y, tr, direction = j.combine(pair, "main", 0)
    width = (x.shape[1]-2)//2
    for g in (0,1):
        ids = direction == g
        avg = x[ids & tr, -2].mean()
        if mode in ("constant","mean"):
            x[ids, -2] = 1 if mode == "constant" else avg
        elif mode in ("center","residual"):
            x[ids, -2] -= avg
    x[:, -1] = x[:, -2]*x[:, width]
    if mode == "trim":
        x[:, [5, width+5]] = np.clip(x[:, [5, width+5]], -1, 1)
    return x, y, tr, direction


def compare(pair, mode, penalty):
    x,y,tr,_ = features(pair, mode)
    error = []
    for count in (0,1,2):
        z = x[:, :x.shape[1]-2+count]
        w = j.fit(z[tr], y[tr], penalty)
        logit = z[~tr]@w
        if mode == "constant":
            a = x[:, :-2].copy()
            if count:
                a[:, 0] *= np.sqrt(2)
            if count == 2:
                a[:, a.shape[1]//2] *= np.sqrt(2)
            check = a[~tr]@j.fit(a[tr], y[tr], penalty)
            if np.max(abs(check-logit)) > 1e-7:
                raise ArithmeticError("duplicate-column identity")
        error.append(j.loss(logit, y[~tr]).mean())
    return error[1]-error[2], error[0]-error[2]


def issues(pair):
    for x in pair:
        seq = x[:, 0].astype(int).tolist()
        if len(seq) == 60:
            yield int(sum(seq) != 30)
        else:
            yield int(sum(seq[:10]) != 5) + sum(sum(seq[i:i+4]) != 2 for i in range(10,110,4))


def audit(people):
    scores = {}
    counts = Counter()
    for pair in people:
        a,b = list(issues(pair))
        counts["bad_decrease"] += a
        counts["bad_increase"] += b
        counts["people"] += int(bool(a+b))
        counts["one_rating"] += any(len(set(x[:,2])) == 1 for x in pair)
        counts["low_both"] += all(2*sum(x[:,0] == x[:,1]) < len(x) for x in pair)
    for name in ("strict", "inclusive"):
        def eligible(pair):
            rates = [int(sum(x[:,0] == x[:,1]))*2-len(x) for x in pair]
            return j.eligible(pair) and (name == "strict" or max(rates)>0)
        kept = [p for p in people if eligible(p)]
        scores[name] = dict(n=len(kept), accuracy=[float(np.mean([x[i][:,0]==x[i][:,1]
                                                   for x in kept])) for i in (0,1)])
    return dict(counts=dict(counts), screens=scores)


def trial(part):
    s, label = part.split("-")
    people = j.source(s)
    if label == "audit":
        return audit(people)
    mode = label.rstrip("0146")
    penalty = int(label[len(mode):])
    if mode in ("balanced","residual"):
        people = [p for p in people if not any(issues(p))]
    out = np.array([compare(pair, mode, penalty) for pair in people])
    rng = np.random.default_rng(20261230)
    draws = out[rng.integers(len(out), size=(10000,len(out)))].mean(axis=1)
    stats = np.vstack([out.mean(axis=0), np.quantile(draws, [.025,.975], axis=0)]).T
    return dict(n=len(out), interaction=stats[0].tolist(), baseline=stats[1].tolist())


def review(rows):
    return dict(flags=[], comparisons={s:{m:rows[s+"-"+m+"4"]["interaction"] for m in MODES}
                                      for s in j.NAMES})
