"""Recompute the projected bounds with the original figure-reading allowances."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import csv
import json
from pathlib import Path
import numpy as np
from quantum.electron_current.collision_light.response.separated_pair import phase
from quantum.electron_current.collision_light.response.pair_contact import figure
from . import packet_limit as pl, packet_controls as controls, packet_screen as scan
from . import flight_scores as fs
from .data import save, sha
from .g_return import jsonable

MICHIGAN = Path(
    "quantum/electron_current/collision_light/response/distorted_return/data/grafe30.csv"
)


def envelopes():
    with MICHIGAN.open() as f:
        michigan = [
            dict(
                observed=float(r["observed"]),
                outer_bar=[float(r["lower_outer"]), float(r["upper_outer"])],
            )
            for r in csv.DictReader(f)
        ]
    out = {}
    for e, extended in [
        ("16.5", [*phase.observations(), *figure.readings()]),
        ("30", michigan),
    ]:
        out[e] = []
        for r, v in zip(scan.p.ds.rows()[e], extended, strict=True):
            if r["observed"] != v["observed"]:
                raise ValueError("Detector mismatch")
            lo, hi = v["outer_bar"]
            out[e].append(dict(r, lower=lo, upper=hi))
    return out


def study(root):
    data = pl.pt.library(root)
    labels, a, b = scan.build(data)
    tables = envelopes()
    base = []
    for name in controls.KEYS:
        energy = name.split("-")[1]
        path = root / "controls" / (name + ".npy")
        if (
            sha(path)
            != json.loads((root / "controls/manifest.json").read_bytes())["files"][name]
        ):
            raise ValueError("Changed controls")
        y = np.load(path, mmap_mode="r")
        rows = tables.get(energy, scan.p.ds.rows()[energy])
        data[name] = (y, None, rows)
        base.append((name, y, rows))
    spin = root / "spin.npz"
    if sha(spin) != json.loads((root / "spin.json").read_bytes())["output"]:
        raise ValueError("Changed spin inputs")
    spinrows = [r for *_, r in fs.spin_labels()]
    with np.load(spin) as inp:
        for name, key in [("spin", "counts"), ("spin-alt", "alternate")]:
            z = inp[key]
            data[name] = (z, None, spinrows)
            base.append((name, z, spinrows))
    extra = []
    for name, y, rows in base:
        for i, r in enumerate(rows):
            if not r["priority"] and not (name.endswith("-100") and i < 25):
                continue
            n, d = y[:, i].T
            if min(d) <= 0:
                raise ValueError("Nonpositive count")
            labels.extend([name + "/" + str(i) + ":" + s for s in ("lower", "upper")])
            extra.extend([n - r["lower"] * d, r["upper"] * d - n])
    labels = np.array(labels)
    a = np.concatenate((a, np.array(extra)))
    b = np.r_[b, np.zeros(len(extra))]
    low = np.char.find(labels, "-16.5/") >= 0
    michigan = np.char.find(labels, "-30/") >= 0
    signed = np.array(
        [
            flag and int(l.split("/")[1].split(":")[0]) < 21
            for l, flag in zip(labels, low)
        ]
    )
    pair = np.char.startswith(labels, "34-16.5/6:") | np.char.startswith(
        labels, "36-30/12:"
    )
    spin = np.char.startswith(labels, "spin/")
    alt = np.char.startswith(labels, "spin-alt/")
    twelve = np.array(
        [
            (s or t) and fs.spin_labels()[int(k.split("/")[1].split(":")[0])][1] == 12
            for k, s, t in zip(labels, spin, alt)
        ]
    )
    original = ~low & ~michigan & ~spin & ~alt
    result = dict(
        code=sha(__file__),
        source=sha(root / "controls/manifest.json"),
        outer=tables,
        tests={},
    )
    for key, add in [
        ("pair", pair),
        ("phases", signed),
        ("michigan", michigan),
        ("all-figures", low | michigan),
        ("main-spin", spin & ~twelve),
        ("spin", spin),
        ("alt-spin", alt),
        ("all", spin | low | michigan),
    ]:
        use = (original | add) & (np.char.find(labels, "/105:") < 0)
        r = pl.solve(labels[use], a[use], b[use], data)
        result["tests"][key] = r
        print(
            key, r["upper"], r.get("minimum", {}).get("certified_minimum"), flush=True
        )
        save(root / "figures.json", jsonable(result))


if __name__ == "__main__":
    study(scan.ROOT)
