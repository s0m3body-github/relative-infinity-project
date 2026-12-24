"""Held probabilities on both angular channels, including third-shell predictions."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from functools import cache
import sys
import numpy as np
from . import g_records as rec, g_third as third
from .data import save, sha
from .g_return import jsonable

cs, ROOT = rec.cs, rec.ROOT


@cache
def timed():
    return set(cs.p.events())


def width(name, i):
    v = float(name.split("/")[1])
    if v and 17257 <= i < 70989 and i not in timed():
        raise ValueError("Untimed path")
    return v if i in timed() else 0.0


def events(cases):
    return sorted(
        {(i, width(name, i)) for name, t in cases.items() for i, w in t["mix"]}
    )


def expected(k, name, cases):
    if k == "A":
        return cases[name]["scores"]["34-p2"]
    if name == rec.COMMON:
        return cases[name]["scores"]["target-H"]
    return rec.read(rec.f.ROOT / "full-H.json")["tests"][name]


def motion(d, cat, i, v):
    if v:
        z, stats = cs.p.cf.Event(d.packets, *cat[i]).pulse(v)
        rel = {j: np.zeros_like(q[0].real) for j, q in z.items()}
        return z, rel, stats["remaining"]
    z, rel = cs.fr.scatter(d.packets, cat[i])
    return z, rel, 0.0


def exits(d):
    rows = {}
    for j, w in d.packets.items():
        labels = w["labels"]
        ix = labels[:, 0]
        en = w["orbitals"][ix]
        g = en[:, 0] == 4
        ze = abs(w["start"]) ** 2
        q = dict(positive=(en[:, 2] > 0), g=g, ground=ix == 0)
        vals = {}
        for tag, test in q.items():
            vals[tag] = ze[:, test].sum(axis=1)
        for sign, offset in (("minus", -1), ("plus", 1)):
            (idx,) = np.flatnonzero(
                (ix == w["visible"][2]) & (labels[:, 1] == j + offset)
            )
            z = w["start"][:, idx]
            vals[sign] = dict(
                probability=abs(z) ** 2, amplitude=np.column_stack([z.real, z.imag])
            )
        rows[j] = dict(
            open=len(ix),
            g_open=int(g.sum()),
            g_positive=int(sum(g & (en[:, 2] > 0))),
            **vals,
        )
    return rows


def predict(atom, cases):
    d = atom.d
    td = third.Third(atom)
    cat = cs.fr.catalog()
    reader = cs.p.cf.Reader(d.packets, d)
    checks = dict(
        flux=0.0,
        remaining=0.0,
        integral=0.0,
        third_order=td.spread,
        third_raw=td.check["spread"],
        order=0.0,
    )
    base, tail = cs.baseline(d)
    terms = {}
    for i, v in events(cases):
        z, rel, residual = motion(d, cat, i, v)
        checks["remaining"] = max(checks["remaining"], residual)
        y = reader.counts(z)[0] if v else d.counts(z, rel)
        for j, t in z.items():
            norm = (abs(t + d.packets[j]["start"]) ** 2).sum(axis=2).mean(axis=0) + rel[
                j
            ].sum(axis=1)
            checks["flux"] = max(checks["flux"], max(abs(norm - 1)))
        terms[i, v] = (y, td.event(z, rel), cs.correction(d, z, rel))
    tests = {}
    for name, t in cases.items():
        y = np.zeros((106, 2))
        h = np.zeros(20)
        sector = base.copy()
        for i, p in t["mix"]:
            val, extra, gain = terms[i, width(name, i)]
            y += p * val
            h += p * extra
            sector += p * gain
        q = sector.sum(axis=(1, 2, 3)) + tail
        checks["integral"] = max(checks["integral"], abs(q[-1] - y[105, 0]))
        checks["order"] = max(checks["order"], abs(q[0] - q[1]))
        r = cs.st.h.read(y)
        r.update(
            orders=q,
            sector_spin=sector[-1].sum(axis=1),
            parts=sector[-1].sum(axis=(0, 2)),
            third=third.score(h, t["level"]),
        )
        tests[name] = r
    if max(checks.values()) > 1.0e-7:
        raise ArithmeticError(checks)
    return dict(
        background=rec.f.t.measure(d),
        third_background=third.score(td.check["prediction"], 1.0),
        exits=exits(d),
        tests=tests,
        checks=checks,
    )


def study(k, which):
    cases = rec.frozen()
    atom = rec.assemble(k, which)
    result = predict(atom, cases)
    result.update(
        code=[sha(m.__file__) for m in (rec, third)] + [sha(__file__)],
        keys=k,
        scope=which,
        inputs=atom.inputs,
        protocol=sha(ROOT / "frozen.sha256"),
        third_protocol=sha(ROOT / "third.sha256"),
        reference=cs.st.h.km.ROWS,
    )
    for name, t in result["tests"].items():
        if which == "base":
            old = expected(k, name, cases)
            np.testing.assert_allclose(
                t["counts"], old["counts"], atol=2.0e-9, rtol=0.0
            )
        h = t["third"]
        print(
            k,
            which,
            name,
            t["merged"],
            t["absolute"]["value"],
            t["missed"],
            h["original"]["passes"],
            h["adjusted"]["missed"],
            h["least"],
            h["most"],
            h["binding"],
            flush=True,
        )
    save(ROOT / f"{which}-{k}.json", jsonable(result))


if __name__ == "__main__":
    for key in sys.argv[2:] or ("A", "H"):
        study(key, sys.argv[1])
