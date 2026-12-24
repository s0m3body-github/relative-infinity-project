"""Rescore newly completed angular extensions and paired incident energies."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path

import numpy as np

from . import pattern_pool as pool
from .data import save, sha
from .g_return import jsonable


def triplet(rows, left, center, right):
    x, y, z = [np.array(t["counts"]) for t in (left, center, right)]
    pairs = x + 2 * y + z
    if min(pairs[:, 1]) <= 0:
        raise ArithmeticError("Unphysical denominator")
    return pool.score(rows, pairs[:, 0] / pairs[:, 1])


def follow(extra, report):
    sw = pool.sw
    if report["calibration"]["code"] != sw.source():
        raise ValueError("Different parent")
    model = sw.Model(sw.LOCAL)
    result = {"extensions": {}, "widths": {}, "missing": [], "inputs": {}}

    def ready(name, n, e, js):
        paths = [extra / sw.ar.a.name(n, e, j) for j in js]
        if not all(p.is_file() for p in paths):
            result["missing"].append(name)
            return False
        result["inputs"].update({p.name: sha(p) for p in paths})
        return True

    mixes = {
        k: v["mixture"]
        for k, v in report["mixtures"]["wide"]["cases"].items()
        if k.endswith("-full") and "mixture" in v
    }
    for key, (n, e, _, _) in model.beams.items():
        if key in report["direct"]["signed-full"]:
            continue
        if ready(key, n, e, [1, 2, 13, 14, 15, 16]):
            result["extensions"][key] = {
                k: pool.replay(model, extra, key, mix) for k, mix in mixes.items()
            }
    for n in (34, 36):
        key = f"{n}-54.4"
        for wide in (False, True):
            js = pool.WIDE if wide else sw.ar.laws.SECTORS
            cases = (
                mixes
                if wide
                else {
                    "signed-angular": report["mixtures"]["basic"]["cases"][
                        "signed-angular"
                    ]["mixture"]
                }
            )
            for offset in pool.ab.OFFSETS:
                name = f"{'wide' if wide else 'basic'}-{n}-{offset:g}"
                energies = [round(54.4 + t, 3) for t in (-offset, offset)]
                if not all(ready(name, n, energy, js) for energy in energies):
                    continue
                panel = result["widths"][name] = {}
                for label, mix in cases.items():
                    a, b = [
                        pool.replay(model, extra, key, mix, t, wide=wide)
                        for t in (-offset, offset)
                    ]
                    center = (
                        report["direct"][label][key]
                        if wide
                        else pool.replay(model, None, key, mix)
                    )
                    panel[label] = {
                        "left": a,
                        "right": b,
                        "center": center,
                        "pooled": triplet(model.rows["54.4"], a, center, b),
                    }
                print(name, len(panel), flush=True)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("extra", type=Path)
    p.add_argument("report", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    save(args.out, jsonable(follow(args.extra, json.loads(args.report.read_bytes()))))
