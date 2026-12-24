"""Refit the tested smooth components and locate the first adverse width."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import flight_smooth as ss
from .data import save, sha
from .g_return import jsonable

fo = ss.fo
ft = fo.ft
fs = fo.fs


def ids_for(ids, families):
    return np.concatenate([ids + j * fs.STRIDE for j in families])


def selector(ids, families, hybrid):
    sep = fs.rp.RESOLVED[ids % len(fs.rp.IDS)] | (ids == 0)
    return np.tile((ids >= 0) if hybrid else sep, len(families))


def study(nodes, source, extra, panel, origin, smooth, cache, out):
    info, ids, a, c, p = fs.load(nodes, source, extra)
    report = json.loads(panel.read_bytes())
    original = json.loads(origin.read_bytes())
    ref = json.loads(smooth.read_bytes())
    if (
        report["digest"] != info["digest"]
        or original["panel"] != sha(panel)
        or ref["origin"] != sha(origin)
        or ref["code"] != sha(ss.__file__)
    ):
        raise ValueError("Different library")
    with np.load(cache, allow_pickle=False) as rec:
        if str(rec["code"]) != sha(ss.__file__) or str(rec["origin"]) != sha(origin):
            raise ValueError("Different smooth calculation")
        keys = rec["keys"]
        np.testing.assert_array_equal(keys, ref["components"])
        orders = list(rec["orders"])
        changes = [rec[tag] for tag in ("angular", "other", "pairs")]
    result = dict(
        panel=sha(panel),
        origin=sha(origin),
        smooth=sha(smooth),
        code=sha(__file__),
        cases={},
    )
    data = (a, c, p)

    def corrected(mix, order):
        t = []
        for v, d in zip(data, changes, strict=True):
            z = fo.pool(mix, ids, v)
            for k, w in mix:
                if k in keys:
                    z += w * d[list(keys).index(k), orders.index(order)]
            t.append(z)
        return fs.report(*t)

    for name in ref["results"]:
        t = corrected(original["cases"][name]["weights"], "uniform-1024")
        np.testing.assert_allclose(
            t["counts"],
            ref["results"][name]["uniform-1024"]["counts"],
            atol=1e-10,
            rtol=0.0,
        )

    def test(name, families, hybrid, widths, smooth_ids=None, **opts):
        sel = selector(ids, families, hybrid)
        design = ids_for(ids, families)[sel]
        ix = np.flatnonzero(sel[: len(ids)])
        blocks = []
        for j in families:
            part, labels = ft.panel(
                a[j, ix], c[j, ix], p[j, ix], ft.km.ALL, widths, **opts
            )
            blocks.append(part)
        if smooth_ids is not None:
            selected = [
                i
                for i, k in enumerate(keys)
                if k in smooth_ids and (hybrid or fs.rp.RESOLVED[k % 192])
            ]
            fam, local = np.divmod(keys[selected], fs.STRIDE)
            v = [
                y[fam, np.searchsorted(ids, local)]
                + d[selected, orders.index("uniform-1024")]
                for y, d in zip(data, changes, strict=True)
            ]
            blocks.append(ft.panel(*v, ft.km.ALL, widths, **opts)[0])
            design = np.r_[design, keys[selected]]
        x = np.concatenate(blocks)
        del blocks, part
        t = ft.decide(x, labels, design)
        t["size"] = len(design)
        if "weights" in t:
            mix = t["weights"]
            if smooth_ids is not None:
                t["details"] = corrected(mix, "uniform-1024")
                t["coarse"] = corrected(mix, "uniform-256")
                t["discrete"] = corrected(mix, "triplet")
            else:
                t["details"] = fs.report(*(fo.pool(mix, ids, v) for v in data))
            t["shared"] = sum(
                w for k, w in mix if not fs.rp.RESOLVED[k % 192] and k % fs.STRIDE != 0
            )
            t["fractions"] = np.bincount(
                [k // fs.STRIDE for k, w in mix], [w for k, w in mix], minlength=8
            )
        result["cases"][name] = t
        print(name, len(t.get("weights", [])), t.get("maximum"), flush=True)
        save(out, jsonable(result))
        return "weights" in t

    four = [i for i, w in original["cases"]["length-256"]["weights"] if i in keys]
    test("smooth-four", [0], False, 1, four)
    test("smooth-all", [0], False, 1, keys, small=True)
    test("smooth-width", [0, 1, 2], True, 2, keys)
    test("spread-small", (0, 7), False, 1, small=True)
    test("spread-width", (0, 5, 6, 7), True, 2)
    if test("hybrid-medium", range(8), True, 3, energies=(), spin=False):
        test("hybrid-medium-all", range(8), True, 3)
    test("hybrid-small", range(8), True, 2, small=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("nodes", "source", "extra", "panel", "origin", "smooth", "cache", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
