"""Resolve a fixed mixture's integrated 2p response into J, spin and source terms."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import causal_library as lib
from .data import save, sha
from .g_return import jsonable

ROOT, p, fr, st, snap = lib.ROOT, lib.p, lib.fr, lib.st, lib.snap


def expand(old, z, release):
    return np.stack(
        [
            abs(old) ** 2,
            2 * (old.conj() * z.mean(axis=0)).real,
            (abs(z) ** 2).mean(axis=0),
            release,
        ]
    )


def baseline(d):
    # All projected modes through J=112, plus the same Born remainder as the detector.
    base = np.zeros((2, 113, 4, 2))
    tail = np.zeros(2)
    for order, proj in enumerate(d.projection):
        tail[order] = proj["born_totals"]["2"]
        blocks = d.run["partials"][str(float(d.e))]
        assert sorted(map(int, blocks)) == list(range(113))
        for key, b in blocks.items():
            j = int(key)
            coeff = np.pi * (2 * j + 1) / d.ki**2
            cols = {
                l: (np.array([complex(*s), complex(*t)]), first)
                for a, l, s, t, first in b["columns"]
                if a == 2
            }
            for a, l, r, i in proj["projected"][key]:
                if a != 2:
                    continue
                orig, first = cols[l]
                v = complex(r, i)
                tail[order] -= coeff * abs(v) ** 2
                base[order, j, 0] += coeff * st.WEIGHT * abs(orig + v - 1j * first) ** 2
    np.testing.assert_allclose(
        base.sum(axis=(1, 2, 3)) + tail, d.total, atol=1.0e-11, rtol=0.0
    )
    return base, tail


def correction(d, z, release):
    terms = np.zeros((2, 113, 4, 2))
    for j, k, old, weight in d.parts:
        for i, b in enumerate(old):
            terms[i, j, 1:] += (
                weight * st.WEIGHT * expand(b, z[j][:, :, k], release[j][:, k])[1:]
            )
    return terms


def resolve(d, key, cases, cat):
    base, tail = baseline(d)
    terms = {}
    timed = set(p.events())
    out = {}
    for name, r in cases.items():
        w = float(name.split("/")[1])
        y = base.copy()
        for i, mass in r["mix"]:
            width = w if i in timed else 0.0
            if (i, width) not in terms:
                if width:
                    t = p.cf.Event(d.packets, *cat[i])
                    z, _ = t.pulse(width)
                    release = {j: np.zeros_like(a[0].real) for j, a in z.items()}
                else:
                    z, release = fr.scatter(d.packets, cat[i])
                terms[i, width] = correction(d, z, release)
            y += mass * terms[i, width]
        q = y.sum(axis=(1, 2, 3)) + tail
        err = abs(q[-1] - r["scores"][key]["prediction"][105])
        if err > 1.0e-9:
            raise ArithmeticError((key, err))
        out[name] = (y, tail, q, err)
    return out


def study():
    f = ROOT / "confirm.json"
    cases = snap.read(f)["tests"]
    cat = lib.entries()
    out = dict(
        code=sha(__file__),
        source=sha(f),
        orders=[224, 320],
        spins=["singlet", "triplet"],
        terms=["baseline", "interference", "scattered", "released"],
        tests={name: {} for name in cases},
    )
    model = st.p.ds.sw.Model(st.h.LIVE)
    for label in ["base", "p1", "p2"]:
        runs = []
        for n in (34, 36):
            key = str(n) if label == "base" else f"{n}-{label}"
            d = st.detector(model, f"{n}-54.4" if label == "base" else key)
            runs.append(resolve(d, key, cases, cat))
        for name in cases:
            (a, tail34, q, u), (b, tail36, r, e) = [run[name] for run in runs]
            parts = (b - a)[-1]
            wave = parts.sum(axis=(1, 2))
            diff = (r - q)[-1]
            lead = np.argsort(-abs(wave))[:6]
            t = dict(
                error=max(u, e),
                difference=diff,
                alternative=(r - q)[0],
                tail=(tail36 - tail34)[-1],
                components=parts.sum(axis=(0, 2)),
                spin=parts.sum(axis=(0, 1)),
                wave=wave,
                fixed34=a[-1],
                fixed36=b[-1],
                order_change=max(abs(q[0] - q[1]), abs(r[0] - r[1])),
                after_match=diff - wave,
                after_match_4_to_9=diff - wave[4:10].sum(),
            )
            out["tests"][name][label] = t
            print(
                name,
                label,
                diff,
                t["components"],
                t["spin"],
                [(int(j), round(wave[j], 6)) for j in lead],
                flush=True,
            )
        save(ROOT / "sectors.json", jsonable(out))


if __name__ == "__main__":
    study()
