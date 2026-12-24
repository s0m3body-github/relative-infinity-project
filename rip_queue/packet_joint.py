"""Simultaneous target tests with one common third-shell scale and fixed offset groups."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)
import argparse
from pathlib import Path
import json
import numpy as np
from . import packet_threshold as pt, packet_screen as scan, packet_study as st
from . import coherence_compare as cc
from .data import save, sha
from .g_return import jsonable


def original():
    t = json.loads(scan.h.FINAL.read_bytes())
    rec = scan.h.run.record(t)
    old = list(dict.fromkeys(map(tuple, rec["specs"])))
    groups = {}
    for entry in t["cases"].values():
        spec = entry["specs"]
        weights = entry["mix"]
        i = 0
        for code, mass in entry["weights"]:
            v = np.zeros(len(old))
            for (_, offset), q in st.p.gt.expand([(code % cc.lib.OFFSET, 1.0)]).items():
                if (
                    abs(spec[i][4] - offset) > 1.0e-12
                    or abs(weights[i][1] - q * mass) > 1.0e-12
                ):
                    raise ValueError("Altered geometry")
                v[old.index(tuple(spec[i]))] += q
                i += 1
            if code in groups:
                np.testing.assert_array_equal(v, groups[code])
            groups[code] = v
        if i != len(spec):
            raise ValueError("Missing offsets")
    return old, np.array(list(groups.values())).T


def catalog(root):
    old, g = original()
    events = [("old", s) for s in old]
    for label, folder in [("packet", root), ("supply", root / "coupled")]:
        with np.load(folder / "nominal/34.npz") as data:
            events.extend(
                (label, (int(a), int(b), float(c))) for a, b, c, _ in data["spec"]
            )
    return events


def lift(trial, g):
    v = np.zeros(g.shape[0])
    extra = []
    for i, w in trial:
        if i < g.shape[1]:
            v += g[:, i] * w
        else:
            extra.append((i - g.shape[1] + g.shape[0], w))
    return [(int(i), v[i]) for i in np.flatnonzero(v > 0)] + extra


def joint(root):
    data = pt.library(root)
    labels, a, b = scan.build(data)
    old, g = original()
    result = dict(grouped=g.shape[1], tests={})
    print("old", len(old), "groups", g.shape, flush=True)
    for k in ("packets", "grouped", "independent", "grouped-limit"):
        s = 1.25 if k.endswith("-limit") else 1.20
        x = a + b[:, None] * s
        if k == "packets":
            x = x[:, len(old) :]
        if k.startswith("grouped"):
            x = np.column_stack((x[:, : len(old)] @ g, x[:, len(old) :]))
        r = scan.game(labels, x)
        if r["lower"] > 0:
            trial = lift(r["trial"], g) if k.startswith("grouped") else r["trial"]
            r["expanded"] = trial
        r["scale"] = s
        print(k, r["lower"], r["upper"], len(r["trial"]), flush=True)
        result["tests"][k] = r
        save(root / "joint.json", jsonable(result))
    return result


if __name__ == "__main__":
    joint(st.ROOT)
