"""One common distribution across angular, spin, third-shell and energy tests."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import two_controls as tc, two_screen as test, two_panel as tp
from . import (
    packet_study as st,
    packet_exact as pe,
    packet_threshold as pt,
    packet_screen as scan,
)
from . import packet_joint as joint, packet_limit as pl, packet_figures as pf
from .data import save, sha
from .g_return import jsonable

ROOT = tp.tr.ROOT
FOLDS = [f"{n}-{h:g}" for h in (0.01, 0.025) for n in (34, 36)]
KEYS = [*tc.pc.KEYS, "spin", *FOLDS]


def array(path, digest):
    if sha(path) != digest:
        raise ValueError(path)
    return np.load(path, mmap_mode="r")


def inputs(root, keys=KEYS):
    spec, new = tp.read(root)
    data = test.stack(pt.library(st.ROOT), new)
    controls = json.loads((root / "controls/manifest.json").read_bytes())
    if controls["input"] != sha(root / "nominal/manifest.json") or controls[
        "code"
    ] != sha(tc.__file__):
        raise ValueError("Controls changed")
    old = json.loads((st.ROOT / "controls/manifest.json").read_bytes())
    beam = json.loads((st.ROOT / "beam.json").read_bytes())
    spin = json.loads((st.ROOT / "spin.json").read_bytes())
    for name in keys:
        fname = name + ".npy"
        if name in FOLDS:
            x = array(st.ROOT / ("fold-" + fname), beam["files"][name])
        elif name.startswith("spin"):
            with array(st.ROOT / "spin.npz", spin["output"]) as f:
                x = f["counts" if name == "spin" else "alternate"]
        else:
            x = array(st.ROOT / "controls" / fname, old["files"][name])
        y = array(root / "controls" / fname, controls["files"][name])
        data[name] = (np.concatenate((x, y)), None)
    return data, len(data["34"][0]) - len(spec)


def system(data, outer=None):
    labels, a, b = scan.build(
        {k: v for k, v in data.items() if k in scan.NAMES or k in FOLDS}
    )
    extra = []
    for name, (y, _) in list(data.items()):
        if name in scan.NAMES or name in FOLDS:
            continue
        e = name.split("-")[-1]
        if name.startswith("spin"):
            rows = [r for *_, r in tc.fs.spin_labels()]
        elif outer and e in outer:
            rows = outer[e]
        else:
            rows = st.p.ds.rows()[e]
        data[name] = (y, None, rows)
        for i, r in enumerate(rows):
            if r["priority"] or e == "100" and i < 25:
                n, d = y[:, i].T
                if min(d) <= 0:
                    raise ValueError("Nonpositive count")
                labels.extend((name + f"/{i}:lower", name + f"/{i}:upper"))
                extra.extend((n - r["lower"] * d, r["upper"] * d - n))
    return (
        np.array(labels),
        np.concatenate((a, np.array(extra))),
        np.r_[b, np.zeros(len(extra))],
    )


def grouped(a, g):
    return np.column_stack((a[:, : len(g)] @ g, a[:, len(g) :]))


def study(root=ROOT):
    data, start = inputs(root)
    old, g = joint.original()
    labels, a, b = system(data)
    spaces = np.array([v.split("/")[0] for v in labels])
    nominal = np.isin(spaces, scan.NAMES)
    width10 = np.isin(spaces, FOLDS[:2])
    width25 = np.isin(spaces, FOLDS[2:])
    high = np.isin(spaces, tc.pc.KEYS[:6])
    low = np.isin(spaces, tc.pc.KEYS[6:])
    spin = spaces == "spin"
    integral = np.char.find(labels, "/105:") >= 0
    full = nominal | high | low | spin
    info = dict(
        code=sha(__file__),
        source=sha(root / "controls/manifest.json"),
        start=start,
        tests={},
    )

    def add(key, mask, groups=g, outer=None, take=True):
        use = mask & ~integral
        r = pl.solve(labels[use], a[use], b[use], data, groups)
        t = r.get("minimum", r)
        s = t.get("estimate")
        if take:
            r["exact"] = pe.verify(
                {k: v[:2] for k, v in data.items()},
                t["dual"],
                outer=outer,
                groups=groups,
            )
        if s is not None and s < 1.25:
            # Put the original merged absolute band back for constructive examples.
            level = min(1.25, max(1.2, (s + 1.25) / 2))
            x = a[mask] + level * b[mask, None]
            if groups is not None:
                x = grouped(x, groups)
            trial = scan.game(labels[mask], x)
            r["example"] = dict(level=level, lower=trial["lower"], upper=trial["upper"])
            if trial["lower"] > 0:
                r["example"]["mix"] = (
                    joint.lift(trial["trial"], groups)
                    if groups is not None
                    else trial["trial"]
                )
        info["tests"][key] = r
        print(
            key,
            mask.sum() // 2,
            r["upper"],
            s,
            r.get("example", {}).get("lower"),
            len(t["dual"]),
            flush=True,
        )
        save(root / "joint.json", jsonable(info))

    add("nominal", nominal, take=False)
    add("high", nominal | high, take=False)
    add("low", nominal | high | low, take=False)
    add("spin", nominal | high | spin, take=False)
    add("full", full)
    add("independent", full, None)
    add("width10", full | width10)
    add("both", full | width10 | width25)
    add("width-only", nominal | width10 | width25)
    outer = pf.envelopes()
    del a
    data = {k: v[:2] for k, v in data.items()}
    new, a, b = system(data, outer)
    np.testing.assert_array_equal(new, labels)
    add("outer", full, outer=outer)
    add("outer-independent", full, None, outer=outer)


if __name__ == "__main__":
    study()
