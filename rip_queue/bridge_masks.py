"""Recompute the signed angular response with f enabled or disabled in J=4 through 9."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from types import SimpleNamespace
import sys
import numpy as np
from . import bridge_compare as c, transit_predict as tp
from .data import save, sha
from .g_return import jsonable

cs, ROOT = c.cs, c.ROOT
st, fr = cs.st, cs.fr
SAMPLES = [m for m in range(64) if m.bit_count() <= 2]
CHECK = [7, 21, 42, 63]


def active(mask):
    if mask not in range(64):
        raise ValueError("Six waves")
    return [j for j in range(4, 10) if mask & 1 << (j - 4)]


def interpolate(table):
    # The joint response is quadratic in six binary switches. Recover counts first.
    v = [table[0].copy() for _ in range(64)]
    for i in SAMPLES[1:]:
        diff = table[i] - v[i]
        for j in range(64):
            if j & i == i:
                v[j] += diff
    return np.array(v)


def detector(key):
    # Only the beam's detector is needed. Verify all archived partial waves.
    n = int(key[:2])
    h = tp.gp.fm.rb.ks.law.inv
    model = SimpleNamespace(
        beams={f"{n}-54.4": (h.beam(tp.gp.fm.rb.ks.law.donors.INPUT, str(n), 16),)}
    )
    return st.detector(model, key)


class Switch:
    def __init__(self, parent, change):
        self.key = c.KEYS[parent]
        self.d = d = detector(self.key)
        self.reader = cs.p.cf.Reader(d.packets, d)
        self.alt = {j: c.packet(change, j) for j in c.JS}
        self.indices = {
            j: sorted({k for i, k, _, _ in d.modes if i == j}) for j in d.packets
        }
        self.diff = {}
        for j, new in self.alt.items():
            w = d.packets[j]
            i = self.indices[j]
            np.testing.assert_array_equal(w["visible"], new["visible"])
            np.testing.assert_array_equal(w["labels"][i], new["labels"][i])
            np.testing.assert_allclose(
                w["orbitals"][w["visible"]],
                new["orbitals"][new["visible"]],
                rtol=0.0,
                atol=1.0e-10,
            )
            # Same radial functions. f is appended after the existing exit labels.
            self.diff[j] = new["start"][:, i] - w["start"][:, i]
        self.catalog = cs.lib.entries()
        self.timed = set(cs.p.events())
        self.cases = c.read(cs.ROOT / "confirm.json")["tests"]
        self.static = {}
        self.max_order = 0.0

    def stationary(self, i):
        if i not in self.static:
            self.static[i] = [
                fr.scatter(w, self.catalog[i]) for w in (self.d.packets, self.alt)
            ]
        return self.static[i]

    def count(self, i, width, waves, swap):
        if width:
            z, _ = cs.p.cf.Event(waves, *self.catalog[i]).pulse(width)
        elif i is not None:
            base, alt = self.stationary(i)
            z = {j: (alt if j in swap else base)[0][j] for j in waves}
        v, rel = {}, {}
        for j, old in self.d.packets.items():
            ix = self.indices[j]
            shape = old["start"].shape
            rel[j] = np.zeros(shape)
            n = 1 if i is None else len(z[j])
            v[j] = np.zeros((n, *shape), complex)
            if i is not None:
                v[j][:, :, ix] = z[j][:, :, ix]
                if not width:
                    rel[j][:, ix] = (alt if j in swap else base)[1][j][:, ix]
            if j in swap:
                v[j][:, :, ix] += self.diff[j]
        if width:
            return self.reader.counts(v)[0]
        return self.d.counts(v, rel)

    def evaluate(self, mask):
        swap = active(mask)
        waves = {j: self.alt[j] if j in swap else x for j, x in self.d.packets.items()}
        cache = {}
        result = [self.count(None, 0.0, waves, swap)]
        for name, t in self.cases.items():
            y = np.zeros_like(result[0])
            for i, b in t["mix"]:
                width = float(name.split("/")[1]) if i in self.timed else 0.0
                if (i, width) not in cache:
                    cache[i, width] = self.count(i, width, waves, swap)
                y += b * cache[i, width]
            result.append(y)
            if not mask:
                np.testing.assert_allclose(
                    y, t["scores"][self.key]["counts"], rtol=0.0, atol=1.0e-9
                )
        return np.array(result)


def study(parent):
    change = {"A": "L", "B": "H"}[parent]
    s = Switch(parent, change)
    table = {m: s.evaluate(m) for m in SAMPLES}
    y = interpolate(table)
    errors = {str(m): float(np.max(abs(y[m] - s.evaluate(m)))) for m in CHECK}
    if max(errors.values()) > 1.0e-9:
        raise ArithmeticError(errors)
    if not np.all(np.isfinite(y)) or np.min(y[:, :, :, 1]) <= 0:
        raise ValueError("Bad detector")
    out = dict(
        code=sha(__file__),
        source=sha(cs.ROOT / "confirm.json"),
        inputs={k: {str(j): sha(c.path(k, j)) for j in c.JS} for k in (parent, change)},
        errors=errors,
        tests={},
    )
    for i, name in enumerate(["background", *s.cases]):
        units = [st.h.read(m[i]) for m in y]
        out["tests"][name] = units
        print(
            parent,
            name,
            [
                (
                    mask,
                    units[mask]["merged"],
                    round(units[mask]["prediction"][105], 7),
                    units[mask]["missed"],
                )
                for mask in (0, 4, 63)
            ],
            sum(t["merged"] == 64 for t in units),
            flush=True,
        )
    save(ROOT / f"switch-{parent}.json", jsonable(out))


if __name__ == "__main__":
    for key in sys.argv[1:] or ("A", "B"):
        study(key)
