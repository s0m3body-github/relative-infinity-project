"""Control the return error across the entire band of stellar dynamical frequencies."""

import cmath
from fractions import Fraction as F
import json
from math import factorial, isqrt
from pathlib import Path
import sys
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import separation as s
from .separation import I, U, r

HERE = Path(__file__).parent
SOURCE = {
    **s.SOURCES,
    **{
        k: sha(HERE / k)
        for k in ("modes.md", "modes.py", "test_modes.py", "separation.json")
    },
}
PREVIOUS = json.loads((HERE / "separation.json").read_bytes())["table"]["32"]
ROLES = (*s.MATERIAL, "secondary")
X, Y, A, H = [s.cells(j, 1)[0] for j in range(4)]
FMAX = s.mass_terms(X, Y)[3] * (A * A / Y + H * H / X)
COVERS = (64, 256, 1024)


def phasor(x):
    half = r.PI / 2
    k = (x.a + x.b + half.a) // (2 * half.a)
    z = x - k * half
    if max(abs(z.a), abs(z.b)) > U:
        raise ArithmeticError("argument reduction")
    c = r.cos_bound(z)
    zz = z * z
    t = I(1)
    for n in range(19, 1, -2):
        t = 1 - t * zz / (n * (n - 1))
    v = z * t
    err = F(1, factorial(20)) if z.a or z.b else F(0)
    v += I(-err, err)
    return ((c, v), (-v, c), (-c, -v), (v, -c))[k % 4]


def stellar(role):
    return "secondary" if role == "secondary" else r.b.MATERIAL[role][0]


def frequency(role):
    m, a = (Y, H) if role == "secondary" else (X, A)
    key = stellar(role)
    return s.angle(m, a, key) / s.TIMES[key]


def panel(t, retained, tail, slope):
    mid = (t.a + t.b) // 2
    x = I.raw(mid, mid)
    a, b = I(-1), I(0)
    for weight, delay in retained:
        c, d = phasor(x * delay)
        a += weight * c
        b += weight * d
    h = I.raw(0, t.b - mid)
    norm = max(abs(a.a), abs(a.b)) ** 2 + max(abs(b.a), abs(b.b)) ** 2
    top = isqrt(norm)
    return top + int(top * top < norm) + tail.b + (h * slope).b


def evaluate(index, role):
    key = stellar(role)
    _, times, weights, clock = r.c.orbits.load(key)
    span = frequency(role)
    retained = []
    tail, slope, total = I(0), I(0), I(0)
    for tau, w in zip(times, weights, strict=True):
        if w < 0 or tau < 0:
            raise ValueError("signed response")
        weight = I(F(w))
        total += weight
        if F(w) <= F(1, 10**14):
            tail += weight
        else:
            d = F(tau) - F(clock)
            slope += weight * abs(d)
            retained.append((weight, I(d)))
    if not F("0.99999999998") <= total.low <= total.high <= F("1.00000000002"):
        raise ValueError("normalization")
    bounds = {}
    for n in COVERS:
        limits = []
        for i in range(index * n // 64, (index + 1) * n // 64):
            start = span.a + (span.b - span.a) * i // n
            stop = span.a + (span.b - span.a) * (i + 1) // n
            t = I.raw(start, stop)
            v = panel(t, retained, tail, slope)
            for x in (float(t.low), float(t.high)):
                check = abs(
                    r.c.response.port(x, times, weights) - cmath.exp(-1j * x * clock)
                )
                if check > v / U + 2.0e-12:
                    raise ArithmeticError("complex check")
            limits.append(v)
        bounds[str(n)] = max(limits)
    return dict(
        meta=dict(
            all=len(weights),
            evaluated=len(retained),
            tail96=tail.b,
            frequency96=[span.a, span.b],
            slope96=slope.b,
            total96=[total.a, total.b],
        ),
        bounds=bounds,
    )


def update(mat, envelopes):
    old = PREVIOUS[mat]["dyadic96"]
    weight = s.ratio(X, Y)
    e1 = I.raw(0, envelopes[mat]["error96"])
    e2 = I.raw(0, envelopes["secondary"]["error96"])
    E = (weight * e1 + (1 - weight) * e2) / 4
    D = E.high * (2 + E.high)
    P = F(old[1], U)
    if D >= 1 - P:
        raise ArithmeticError("enclosure too wide")
    minimum = F(old[0], U) * (1 - D / (1 - P)) / (1 + 4 * D)
    qbounds = {}
    for w, z in zip(s.WIDTHS, old[1:], strict=True):
        q = F(z, U) + D * (1 + w * FMAX.high / (1 - FMAX.high))
        qbounds[str(w)] = dict(
            upper96=I(q).b, upper=float(q), relative=float(max(0, (1 - q) / (1 + q)))
        )
    examples = []
    for state in s.BOUND["winner"]["states"]:

        def case(mode):
            return r.c.survey_point(
                r.P, state[:2], state[2:4], 0, 0.25, mode, r.b.MATERIAL[mat]
            )["power"]

        original, full = case("rms"), case("spectrum")
        if abs(full - original) > float(D) + 1e-12:
            raise ArithmeticError("earlier pair")
        examples.append(dict(single=original, modes=full))
    return dict(
        power_error=float(D),
        power_error96=I(D).b,
        spin_lower=float(minimum),
        lower96=I(minimum).a,
        widths=qbounds,
        earlier_pair=examples,
    )


def join():
    tests = unittest.defaultTestLoader.loadTestsFromName(__package__ + ".test_modes")
    if not unittest.TextTestRunner().run(tests).wasSuccessful():
        raise ArithmeticError("mode checks")
    packets, ids = collect("j0651-mode-tile", s.GRID, lambda q: q["sources"] == SOURCE)
    envelopes = {}
    for k in ROLES:
        rows = [p["row"][k] for p in packets.values()]
        meta = rows[0]["meta"]
        if any(z["meta"] != meta for z in rows):
            raise ArithmeticError("mixed modes")
        covers = {str(n): max(z["bounds"][str(n)] for z in rows) for n in COVERS}
        envelopes[k] = dict(meta=meta, covers=covers, error96=min(covers.values()))
    return dict(
        inputs=ids,
        sources=SOURCE,
        unit=U,
        envelopes=envelopes,
        f_upper96=FMAX.b,
        results={key: update(key, envelopes) for key in s.MATERIAL},
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        index = int(sys.argv[1])
        evidence(
            "reading",
            dict(
                parameters=dict(tile=index),
                sources=SOURCE,
                row={role: evaluate(index, role) for role in ROLES},
            ),
        )
    else:
        evidence("summary", join())
    verdict("diagnostic")
