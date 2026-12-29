"""Within-condition, within-participant test of two fixed readouts of one number."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import t

from . import data as d

TIMELINES = ("1A", "1C", "2A", "2B", "2C")
REPEATS = 1000


def center(x, cells):
    out = np.empty_like(x, dtype=float)
    for idx in cells:
        out[idx] = x[idx] - x[idx].mean(axis=0)
    return out


def project(x, cells):
    xc = center(x, cells)
    if np.linalg.matrix_rank(xc) < 2:
        raise ValueError("Singular within-condition response times")
    return np.linalg.solve(xc.T @ xc, xc.T)


def det(b):
    return b[..., 0, 0]*b[..., 1, 1] - b[..., 1, 0]*b[..., 0, 1]


def conversions(width, cells, recorded, estimated):
    """Apply three scales (ms/pixel) and two interventions on the widths."""
    fixed = np.empty_like(width, dtype=float)
    for idx in cells:
        fixed[idx] = width[idx].mean(axis=0)
    only_second = np.column_stack((width[:, 0], fixed[:, 1]))
    return {"constant": 4*width, "recorded": recorded[:, None]*width,
            "estimated": estimated[:, None]*width,
            "constant_fixed2": 4*only_second, "constant_fixed12": 4*fixed,
            "recorded_fixed2": recorded[:, None]*only_second,
            "recorded_fixed12": recorded[:, None]*fixed}


def ranks(x, y, cells):
    signs = []
    for idx in cells:
        i, j = (idx[k] for k in np.triu_indices(len(idx), k=1))
        dx = x[i] - x[j]
        opposite = dx[:, 0]*dx[:, 1] < 0
        signs.append(np.sign(dx*(y[i]-y[j]))[opposite])
    s = np.concatenate(signs)
    if not len(s):
        return dict(pairs=0)
    first, second = (1+s.mean(axis=0))/2
    return dict(pairs=len(s), first=float(first), second=float(second),
                both=float(np.all(s > 0, axis=1).mean()),
                reversed=float(np.all(s < 0, axis=1).mean()))


def shuffled(p, y, cells, seed):
    rng = np.random.default_rng(seed)
    perm = np.empty((REPEATS, len(y)), dtype=int)
    for idx in cells:
        perm[:, idx] = idx[rng.random((REPEATS, len(idx))).argsort(axis=1)]
    # One row index for both reports, including their common measurement error.
    return det(np.einsum("ij,sjk->sik", p, y[perm]))


def report(exp, f, idx, seed):
    cols = ("SOA", *d.CONDITIONS["scale" if exp == "total" else exp])
    cells = d.groups(*(f[k][idx] for k in cols))
    x = np.column_stack([f[k][idx] for k in ("RT1", "RT2")])
    p = project(x, cells)
    if exp == "scale":
        y = np.column_stack([f[k][idx] for k in ("IRT1", "IRT2")])
        outputs = {"direct": y}
    elif exp == "total":
        y = np.repeat(f["ITT"][idx, None], 2, axis=1)
        outputs = {"duplicated": y}
    else:
        width = np.column_stack([f["R"+k+"X"][idx]-f["S"+k+"X"][idx] for k in "12"])
        outputs = conversions(width, cells, f["timeTrial"][idx]/1000,
                              (2000 + 4*(f["TrialX"][idx]-340))/1000)
        y = outputs["constant"]
    fits = {k: (p @ center(v, cells)).tolist() for k, v in outputs.items()}
    row = dict(n=len(idx), cells=len(cells), fits=fits, ranks=ranks(x, y, cells),
               condition=float(np.linalg.cond(center(x, cells))))
    if seed is not None:
        halves = []
        for j in np.array_split(np.arange(len(idx)), 2):
            sub = d.groups(*(f[k][idx[j]] for k in cols))
            halves.append(project(x[j], sub) @ center(y[j], sub))
        a, b = halves
        row["cross"] = float((det(np.column_stack((a[:, 0], b[:, 1]))) +
                              det(np.column_stack((b[:, 0], a[:, 1]))))/2)
        row["shuffled"] = shuffled(p, center(y, cells), cells, seed).tolist()
    return row


def participants(root, exp, start=0, stop=16):
    f = d.load(root, exp)
    people = np.unique(f["Participant"])
    _, ok = d.keep(exp, f)
    rows = []
    for i in range(start, stop):
        who = f["Participant"] == people[i]
        tasks = [("scale", "IRT"), ("total", "ITT")] if exp == "scale" else [(exp, None)]
        for label, task in tasks:
            loc = np.flatnonzero(who if task is None else who & (f["IntroTask"] == task))
            # The scale file restarts trial indices in each block.
            idx = loc[np.lexsort((f["i"][loc], f["block"][loc]))]
            if len(d.groups(f["block"][idx], f["i"][idx])) != len(idx):
                raise ValueError("Ambiguous trial order")
            seed = 20261229 + 16*d.EXPERIMENTS.index(exp)+i if label != "total" else None
            rows.append(dict(group=label, all=report(label, f, idx, seed),
                             kept=report(label, f, idx[ok[idx]], None)))
    return rows


def interval(z):
    m = float(z.mean())
    h = float(t.ppf(.9875, len(z)-1)*z.std(ddof=1)/np.sqrt(len(z)))
    return dict(mean=m, student=[m-h, m+h])


def summary(rows, main):
    out = dict(people=len(rows), trials=sum(r["n"] for r in rows),
               maximum_condition=max(r["condition"] for r in rows), fits={})
    for key in rows[0]["fits"]:
        b = np.array([r["fits"][key] for r in rows])
        z = det(b)
        out["fits"][key] = dict(slopes=b.mean(axis=0).tolist(), determinant=interval(z),
                                second=interval(b[:, 1, 1]))
    valid = [r["ranks"] for r in rows if r["ranks"]["pairs"]]
    out["ranks"] = dict(people=len(valid), pairs=sum(r["pairs"] for r in valid),
                        **{k: float(np.mean([r[k] for r in valid]))
                           for k in ("first", "second", "both", "reversed") if valid})
    if main:
        key = "direct" if "direct" in out["fits"] else "constant"
        b = np.array([r["fits"][key] for r in rows])
        z = det(b)
        rng = np.random.default_rng(41387)
        boot = z[rng.integers(len(z), size=(20000, len(z)))].mean(axis=1)
        null = np.mean([r["shuffled"] for r in rows], axis=0)
        out.update(positive=int(sum(z > 0)), cross=interval(np.array([r["cross"] for r in rows])),
                   deletions=sorted(((z.sum()-z)/(len(z)-1)).tolist()),
                   bootstrap=np.quantile(boot, [.0125, .9875]).tolist(),
                   shuffle=dict(repeats=len(null), mean=float(null.mean()),
                                quantiles=np.quantile(null, [0, .0125, .9875, 1]).tolist(),
                                at_least_observed=int(sum(null >= z.mean()))))
    return out


def combine(rows):
    results = {}
    for name in (*d.EXPERIMENTS, "total", "pooled"):
        groups = TIMELINES if name == "pooled" else [name]
        batch = [r for r in rows if r["group"] in groups]
        if len(batch) != 16*len(groups):
            raise ValueError("Missing or repeated participants")
        results[name] = {k: summary([r[k] for r in batch], k == "all" and name != "total")
                         for k in ("all", "kept")}
    passed = {}
    for sample, key in (("scale", "direct"), ("pooled", "constant")):
        fit = results[sample]["all"]["fits"][key]
        passed[sample] = bool(min(np.diag(fit["slopes"])) > 0 and fit["determinant"]["student"][0] > 0)
    return dict(samples=results, criterion=passed, both=all(passed.values()))


def replay(root):
    audits = {k: d.audit(k, d.load(root, k)) for k in d.EXPERIMENTS}
    if any(v["flags"] for v in audits.values()):
        raise ValueError("Input audit failed")
    return dict(inputs=audits, analysis=combine([r for k in d.EXPERIMENTS
                                               for r in participants(root, k)]))


if __name__ == "__main__":
    print(json.dumps(replay(Path(sys.argv[1])), indent=2, allow_nan=False))
