"""Within-stimulus oriented areas and an independent pair reconstruction."""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import t

from . import data as d, exclusions


@lru_cache(maxsize=None)
def triples(n):
    return np.array(list(combinations(range(n), 3)), dtype=int).reshape(-1, 3).T


def area(z, idx):
    i, j, k = idx
    u, v = z[j]-z[i], z[k]-z[i]
    return u[:, 0]*v[:, 1] - u[:, 1]*v[:, 0]


def direction(x, idx):
    a = area(x, idx)
    signs = np.sign(a)
    # Revisit near-cancellation with the exact decimal values read from the table.
    cutoff = 100*np.finfo(float).eps * max(1., float(np.max(abs(x))))**2
    for m in np.flatnonzero(abs(a) <= cutoff):
        i, j, k = idx[:, m]
        q, r, s = [[Fraction(str(v)) for v in x[row]] for row in (i, j, k)]
        exact = (r[0]-q[0])*(s[1]-q[1]) - (r[1]-q[1])*(s[0]-q[0])
        signs[m] = int(exact > 0) - int(exact < 0)
    return signs


def pairs(x, y):
    i, j = np.triu_indices(len(x), k=1)
    return (x[j]-x[i]).T @ (y[j]-y[i]) / len(x)


def determinant(b):
    return float(b[0, 0]*b[1, 1] - b[0, 1]*b[1, 0])


def integers(z):
    if not np.all(z == np.rint(z)):
        raise ValueError("Check measurement precision")
    return np.rint(z).astype(np.int64)


def timeline(w, duration):
    # Numerator arrays and one denominator per cell, to preserve exact collinearity.
    w, length = integers(w), integers(duration)[:, None]
    n = len(w)
    frozen = np.broadcast_to(w.sum(axis=0), w.shape)
    second = np.column_stack((n*w[:, 0], frozen[:, 1]))
    return dict(raw=(4*w, 1), recorded=(w*length, 1000),
                fixed2=(second*length, n*1000), fixed12=(frozen*length, n*1000))


def responses(group, f, idx):
    if group == "scale":
        y = np.column_stack([f[k][idx] for k in ("IRT1", "IRT2")])
        return {"raw": (integers(y*1000), 1000)}
    if group == "total":
        y = np.repeat(f["ITT"][idx, None], 2, axis=1)
        return {"raw": (integers(y*1000), 1000)}
    w = np.column_stack([f["R"+j+"X"][idx]-f["S"+j+"X"][idx] for j in "12"])
    return timeline(w, f["timeTrial"][idx])


def person(group, f, cells):
    sums = defaultdict(lambda: np.zeros(4))
    xx, xy = np.zeros((2, 2)), np.zeros((2, 2))
    peak = 0.
    for loc in cells:
        idx = np.array(loc)
        n = len(idx)
        x = np.column_stack((f["RT1"][idx], f["RT2"][idx]))
        tri = triples(n)
        dx, sign = area(x, tri), direction(x, tri)
        i, j, k = f["block"][idx][tri]
        separate = (i != j) & (j != k) & (k != i)
        xx += pairs(x, x)
        for key, (y, den) in responses(group, f, idx).items():
            if np.max(abs(y)) >= 2**30:
                raise ValueError("Unsafe int64 product")
            dy = area(y, tri)/float(den**2)
            v = sign*dy
            sums[key] += len(v), v.sum(), sum(v > 0), sum(v == 0)
            if key == "raw":
                cross = pairs(x, y/den)
                xy += cross
                lhs, rhs = dx @ dy, n*determinant(cross)
                scale = max(1., np.abs(dx*dy).sum(), n*np.linalg.norm(cross)**2)
                peak = max(peak, abs(lhs-rhs)/scale)
                s = v[separate]
                sums["blocks"] += len(s), s.sum(), sum(s > 0), sum(s == 0)
    result = {}
    for key, (n, score, positive, tied) in sums.items():
        if n:
            result[key] = dict(triples=int(n), score=float(score/n),
                               agree=float((positive+.5*tied)/n), ties=int(tied))
    if "raw" not in result or determinant(xx) <= 0:
        raise ValueError("No triples or rank loss")
    return dict(pair=determinant(xy)/determinant(xx), peak=float(peak), measures=result)


def evaluate(root, exp):
    f = d.load(root, exp)
    kept, audit = exclusions.audit(exp, f)
    original, mask = d.keep(exp, f)
    if audit["counts"] != original or not np.array_equal(mask, kept):
        raise ValueError("Two filter implementations differ")
    cols = ("SOA", *d.CONDITIONS[exp])
    groups = defaultdict(list)
    for selected in ("all", "kept"):
        cells = defaultdict(lambda: defaultdict(list))
        for i, p in enumerate(f["Participant"]):
            if selected == "kept" and not kept[i]:
                continue
            label = "total" if exp == "scale" and f["IntroTask"][i] == "ITT" else exp
            cells[label, p][tuple(f[k][i] for k in cols)].append(i)
        for (label, _), cell in sorted(cells.items()):
            groups[label].append(dict(sample=selected, **person(label, f, cell.values())))
    return dict(flags=[], exclusions=audit, groups=dict(groups))


def stats(rows, key):
    valid = [r["measures"][key] for r in rows if key in r["measures"]]
    n = len(valid)
    out = dict(people=n, missing=len(rows)-n, triples=sum(r["triples"] for r in valid))
    if n < 2:
        return out
    z = np.array([r["score"] for r in valid])
    m = float(z.mean())
    h = float(t.ppf(.9875, n-1)*z.std(ddof=1)/np.sqrt(n))
    omit = (z.sum()-z)/(n-1)
    out.update(positive=int(sum(z > 0)), mean=m, student=[m-h, m+h],
               deletion_range=[float(omit.min()), float(omit.max())],
               ties=sum(r["ties"] for r in valid),
               agreement=float(np.mean([r["agree"] for r in valid])))
    return out


def combine(rows):
    baseline = json.loads((d.HERE/"results.json").read_text())
    samples = {}
    peak = pair_error = 0.
    for label in (*d.EXPERIMENTS, "total", "pooled"):
        samples[label] = {}
        selected = ("1A", "1C", "2A", "2B", "2C") if label == "pooled" else [label]
        for sample in ("all", "kept"):
            group = []
            for key in selected:
                people = rows["scale" if key == "total" else key]["groups"][key]
                group.extend(r for r in people if r["sample"] == sample)
            if len(group) != len(selected)*16:
                raise ValueError("Incomplete sample")
            fit = {"scale": "direct", "total": "duplicated"}.get(label, "constant")
            target = baseline["analysis"]["samples"][label][sample]["fits"][fit]
            pair = float(np.mean([r["pair"] for r in group]))
            pair_error = max(pair_error, abs(pair-target["determinant"]["mean"]))
            peak = max(peak, max(r["peak"] for r in group))
            keys = ["raw", "blocks"]
            if fit == "constant":
                keys.extend(["recorded", "fixed2", "fixed12"])
                if any(r["measures"]["fixed12"]["ties"] != r["measures"]["raw"]["triples"]
                       for r in group):
                    raise ValueError("Frozen ratios should be flat")
            samples[label][sample] = dict(pair=pair, **{k: stats(group, k) for k in keys})
    if peak >= 1e-10 or pair_error >= 1e-10:
        raise ValueError(("Geometry or pair discrepancy", peak, pair_error))
    return dict(samples=samples, peak_normalized_identity_error=peak, peak_pair_error=pair_error,
                exclusions={k: rows[k]["exclusions"] for k in d.EXPERIMENTS},
                passes={k: samples[k]["all"]["raw"]["student"][0] > 0 for k in ("scale", "pooled")})


if __name__ == "__main__":
    print(json.dumps(combine({e: evaluate(Path(sys.argv[1]), e) for e in d.EXPERIMENTS}),
                     indent=2, allow_nan=False))
