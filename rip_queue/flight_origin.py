"""Remove one physical ingredient at a time and refit the joint hydrogen test."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import flight_trials as ft
from .data import save, sha
from .g_return import jsonable

fs = ft.fs
fm = fs.fm


def groups():
    return {
        **{name: (0, j) for j, name in enumerate(fm.FAMILIES) if j},
        "spread": (0, 5, 6, 7),
        "release": (0, 1, 2, 3, 4),
    }


def pool(mix, ids, values, keep=None):
    k, weights = zip(*mix, strict=True)
    family, loc = np.divmod(k, fs.STRIDE)
    ix = np.searchsorted(ids, loc)
    np.testing.assert_array_equal(ids[ix], loc)
    if keep is not None:
        family = np.where(np.isin(family, keep), family, 0)
    return np.einsum("i,i...->...", weights, values[family, ix])


def study(nodes, source, extra, panel, out):
    base = json.loads(panel.read_bytes())
    info, ids, a, c, p = fs.load(nodes, source, extra)
    if base["digest"] != info["digest"] or base["trials"] != sha(ft.__file__):
        raise ValueError("Different panels")
    result = dict(panel=sha(panel), code=sha(__file__), cases={}, removed={})
    sep = fs.rp.RESOLVED[ids % len(fs.rp.IDS)] | (ids == 0)

    def report(mix, keep=None):
        return fs.report(*(pool(mix, ids, v, keep) for v in (a, c, p)))

    def test(name, families, selected=sep, widths=1, **kwargs):
        ix = np.flatnonzero(selected)
        chunks = []
        for j in families:
            v, labels = ft.panel(
                a[j, ix], c[j, ix], p[j, ix], ft.km.ALL, widths, **kwargs
            )
            chunks.append(v)
        x = np.concatenate(chunks)
        del chunks, v
        keys = np.concatenate([ids[ix] + j * fs.STRIDE for j in families])
        t = ft.decide(x, labels, keys)
        if "weights" in t:
            mix = t["weights"]
            t["details"] = report(mix)
            t["fractions"] = np.bincount(
                [k // fs.STRIDE for k, w in mix], [w for k, w in mix], minlength=8
            )
        result["cases"][name] = t
        print(name, len(t.get("weights", [])), t.get("maximum"), flush=True)
        save(out, jsonable(result))
        return "weights" in t

    mix = base["cases"]["plus-full"]["weights"]
    for name, keep in [
        ("fixed", ()),
        ("no-release", groups()["spread"]),
        ("no-spread", groups()["release"]),
    ]:
        result["removed"][name] = report(mix, keep)
    for name, group in groups().items():
        test(name, group)
    test("small", range(8), small=True)
    test("width-alone", range(8), widths=2, energies=(), spin=False)
    test("width", range(8), widths=2)
    test("hybrid-width", range(8), ids >= 0, widths=2)
    test("hybrid-width50", range(8), ids >= 0, widths=2, energies=(100, 50))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("nodes", "source", "extra", "panel", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
