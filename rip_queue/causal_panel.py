"""Recompute the dynamic point contributions on a fixed set of detector panels."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import causal_field as cf
from .data import save, sha
from .g_return import jsonable

cp, fr, st, snap = cf.cp, cf.fr, cf.st, cf.snap
ROOT = snap.ROOT
DIR = ROOT / "panel"
WIDTHS = (0.0, *cp.WIDTHS)
SPIN = fr.tr.fs.fm.spin.KEYS
NAMES = fr.tj.scan.NAMES
HS = (0.01, 0.025, 0.05, 0.1)


def events():
    return dict(
        sorted(
            {
                i: (g, args)
                for k, t in snap.original().items()
                for i, w, g, args in t["events"]
                if len(args) == 3 and g in ("two", "supply")
            }.items()
        )
    )


def identity(cat):
    return jsonable(
        dict(
            code=[sha(m.__file__) for m in (cf, cp, snap, fr, st, st.donor, cf.ts)]
            + [sha(__file__)],
            inputs=sha(ROOT / "offsets.json"),
            widths=WIDTHS,
            events=list(cat.items()),
        )
    )


def panels(m):
    for name in NAMES:
        d = st.detector(m, name + "-54.4" if name in ("34", "36") else name)
        yield name, cf.Reader(d.packets, d, third=name in ("34", "36"))
    for name in [*fr.tj.tc.pc.KEYS, "12-54.4", "12-100", "12-50", "12-54", "12-16.5"]:
        d = st.detector(m, name)
        yield name, cf.Reader(d.packets, d)
    for n, e in SPIN:
        key = f"{n}-{e}"
        waves = fr.fa.pool.pb.packets(st.h.LIVE, st.h.EXTRA, n, e, fr.fa.pool.WIDE)
        yield key, cf.Reader(waves, None, m=m, key=key)
    for h in HS:
        for n in (34, 36):
            for v in (-h, h):
                d = fr.tj.tc.off(m, n, v)
                yield f"{n}-delta-{v:g}", cf.Reader(d.packets, d)
    archive = snap.read(ROOT / "offsets.json")["reports"]
    for key, d, digest in fr.fresh(m, ROOT):
        if archive[key] != digest:
            raise ValueError("Changed wave report")
        yield key, cf.Reader(d.packets, d)


def evaluate(r, catalog):
    count, third, stored, summary = [], [], [], []
    worst = 0.0
    for i, (kind, args) in catalog.items():
        event = cf.Event(r.waves, kind, args)
        check, release = fr.scatter(r.waves, (kind, args))
        err = max(np.max(abs(a - check[j])) for j, a in event.dc.items())
        worst = max(worst, err)
        if err > 1.0e-8:
            raise ArithmeticError(("Stationary disagreement", i, err))
        y, t = r.counts(event.dc)
        rows = [y]
        terms = [] if t is None else [t]
        details = []
        probs = []
        for width in cp.WIDTHS:
            z, meta = event.pulse(width)
            y, t = r.counts(z)
            rows.append(y)
            if t is not None:
                terms.append(t)
            probs.append(
                [[meta["stored"].get(f"{j}/{s}", 0.0) for s in (0, 1)] for j in r.waves]
            )
            details.append(
                [
                    meta[k]
                    for k in (
                        "duration",
                        "delay",
                        "max_storage",
                        "defect",
                        "remaining",
                        "rounds",
                    )
                ]
            )
        count.append(rows)
        third.append(terms)
        summary.append(details)
        stored.append(probs)
    return dict(
        counts=np.array(count),
        third=np.array(third),
        summary=np.array(summary),
        stored=np.array(stored),
        stationary=worst,
    )


def study():
    DIR.mkdir(exist_ok=True)
    file = DIR / "manifest.json"
    cat = events()
    doc = identity(cat)
    index = snap.read(file) if file.exists() else dict(identity=doc, files={})
    if index["identity"] != doc:
        raise ValueError("Different pulse experiment")
    for name, r in panels(st.p.ds.sw.Model(st.h.LIVE)):
        path = DIR / (name + ".npz")
        if (
            name in index["files"]
            and path.exists()
            and sha(path) == index["files"][name]
        ):
            continue
        print("begin", name, flush=True)
        result = evaluate(r, cat)
        np.savez_compressed(path, **result)
        index["files"][name] = sha(path)
        save(file, index)
        print(
            name, result["stationary"], result["summary"].max(axis=(0, 1)), flush=True
        )


if __name__ == "__main__":
    study()
