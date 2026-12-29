"""What changed when the two papers' trial exclusions were applied?"""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import t
from . import data as d, triangles as tr

STEPS = ("all", "correct", "trimmed", "kept")
TIMELINES = ("1A", "1C", "2A", "2B", "2C")


def decompose(counts, scores):
    """Rows are successive subsets. Columns are stimulus cells within one person."""
    if np.any(np.diff(counts, axis=0) > 0) or np.any(counts.sum(axis=1) == 0):
        raise ValueError("Require nested trial sets with surviving triples")
    results = []
    for i, (n, y) in enumerate(zip(counts, scores, strict=True)):
        m = float(y.sum()/n.sum())
        row = dict(mean=m, triples=int(n.sum()), cells=int((n > 0).sum()))
        if i:
            live = n > 0
            old = scores[i-1, live]/counts[i-1, live]
            expected = float(old @ n[live] / n.sum())
            row.update(expected=expected, mix=expected-results[-1]["mean"], within=m-expected)
        results.append(row)
    return results


def masks(exp, f):
    full = np.ones(len(f["Participant"]), bool)
    correct = (f["Hit1"] == 1) & (f["Hit2"] == 1)
    trimmed = correct.copy()
    for cell in d.groups(f["Participant"], f["SOA"], d.difficulty(exp, f)):
        loc = cell[correct[cell]]
        x = np.column_stack((f["RT1"][loc], f["RT2"][loc]))
        delta = abs(x-x.mean(axis=0))
        cut = 3*x.std(axis=0, ddof=1)
        trimmed[loc] = np.all(delta < cut if exp == "scale" else delta <= cut, axis=1)
    iri = f["IRI"] if exp == "scale" else f["timeR2"]-f["timeR1"]
    keep = trimmed & (iri > 100)
    counts, mask = d.keep(exp, f)
    stack = np.stack((full, correct, trimmed, keep))
    if counts != stack.sum(axis=1).tolist() or not np.array_equal(keep, mask):
        raise ValueError("Cuts disagree")
    return stack


def evaluate(root, exp):
    f = d.load(root, exp)
    passes = masks(exp, f)
    rows = []
    for p in np.unique(f["Participant"]):
        who = f["Participant"] == p
        if exp == "scale":
            who &= f["IntroTask"] == "IRT"
        idx = np.flatnonzero(who)
        counts, scores = [], []
        for loc in d.groups(*(f[k][idx] for k in ("SOA", *d.CONDITIONS[exp]))):
            if len(loc) < 3:
                continue
            j = idx[loc]
            tri = tr.triples(len(loc))
            x = np.column_stack((f["RT1"][j], f["RT2"][j]))
            y, den = tr.responses(exp, f, j)["raw"]
            z = tr.direction(x, tri)*tr.area(y, tri)/den**2
            active = np.all(passes[:, j[tri]], axis=1)
            counts.append(active.sum(axis=1))
            scores.append(active @ z)
        steps = decompose(np.array(counts).T, np.array(scores).T)
        for k, n in zip(steps, passes[:, idx].sum(axis=1)):
            k["trials"] = int(n)
        rows.append(steps)
    return dict(flags=[], rows=rows)


def interval(z):
    m = float(np.mean(z))
    h = float(t.ppf(.9875, len(z)-1) * np.std(z, ddof=1) / np.sqrt(len(z)))
    return dict(mean=m, student=[m-h, m+h])


def summary(rows):
    out = {}
    for i, key in enumerate(STEPS):
        step = [r[i] for r in rows]
        fields = ("mean", "within", "mix") if i else ("mean",)
        out[key] = {k: sum(z[k] for z in step) for k in ("trials", "triples", "cells")}
        for field in fields:
            out[key]["score" if field == "mean" else field] = interval([z[field] for z in step])
        if i:
            out[key]["change"] = interval([r[i]["mean"]-r[i-1]["mean"] for r in rows])
    out["change_all_to_kept"] = interval([r[-1]["mean"]-r[0]["mean"] for r in rows])
    return out


def combine(rows):
    prior = json.loads((d.HERE/"triangle-results.json").read_text())["samples"]
    samples = {e: summary(rows[e]["rows"]) for e in d.EXPERIMENTS}
    samples["pooled"] = summary([r for e in TIMELINES for r in rows[e]["rows"]])
    for key, sample in samples.items():
        for name in ("all", "kept"):
            ref = prior[key][name]["raw"]
            if (abs(sample[name]["score"]["mean"]-ref["mean"]) > 1e-8
                    or sample[name]["triples"] != ref["triples"]):
                raise ValueError(("Archived endpoint changed", key, name))
    omit = {e: {name: interval([r[i]["mean"] for k in TIMELINES if k != e for r in rows[k]["rows"]])
                for i, name in ((0, "all"), (-1, "kept"))} for e in TIMELINES}
    return dict(samples=samples, omitted_experiment=omit)


if __name__ == "__main__":
    print(json.dumps(combine({e: evaluate(Path(sys.argv[1]), e) for e in d.EXPERIMENTS}),
                     indent=2, allow_nan=False))
