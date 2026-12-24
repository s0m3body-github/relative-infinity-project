"""Enclose the J0651 heat budget at any rate shared by the two radiation laws."""

from fractions import Fraction as F
import io
import json
from pathlib import Path
import sys
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .. import separation as s
from . import energy as e
from .energy import I, U, r, OSTAR, SOLAR, RS

HERE = Path(__file__).parent
SOURCES = {
    **e.SOURCES,
    **{
        path: sha(HERE / path)
        for path in ("cover.md", "cover.py", "test_cover.py", "replay.json")
    },
}
PAIR = s.BOUND["winner"]["states"]
LEVELS = (8, 16, 32, 64)
EDGE = LEVELS[-1]
TABLE = dict(star=[0, 1], strip=list(range(16)))
TILES = dict(tile=list(range(64)))
L, H = (I(F(z)) for z in (e.previous.L, e.previous.H))
T = s.cbrt(OSTAR * SOLAR)
SPEED = F(299792458, 1000) * T
A0 = 10**12 * 192 * r.PI / 5 * T * T * T * T * T
INCL = r.cos_bound(I(F(1), F("10.2")) * r.PI / 180)
KEYS = (
    "common",
    "primary",
    "secondary",
    "difference",
    "common_primary",
    "common_secondary",
    "split_primary",
    "split_secondary",
)


def orbit(x, y):
    # G is the magnitude in 10^-12 s/s. K1 in km/s.
    mroot = s.cbrt(x + y)
    G = A0 * x * y / mroot
    alpha, _, _, fac = s.mass_terms(x, y)
    return G, SPEED * mroot * alpha * INCL, fac, alpha


def moment(j):
    _, times, weights, _ = r.c.orbits.load(r.c.orbits.ECLIPSE[j])
    if not all(w >= 0 for w in weights):
        raise ArithmeticError("signed response")
    return I(sum(F(w) * F(t) ** 2 for w, t in zip(weights, times, strict=True))).b


def endpoint(j, mass, radius):
    freq = 2 * OSTAR * ((I(radius) * radius * radius * RS**3) / (SOLAR * mass)).sqrt()
    key = r.c.orbits.ECLIPSE[j]
    a, b = e.phasors(freq, key)
    _, t, w, _ = r.c.orbits.load(key)
    direct = r.c.response.port(float(freq.low), t, w)
    if abs(direct - complex(float(a.low), float(b.low))) > 1.0e-11:
        raise ArithmeticError("direct sum")
    return [freq.a, freq.b, a.a, b.a, a.b, b.b]


def edge(j, i):
    v, d = map(lambda z: F(str(z)), r.BOX[j])
    return v - 2 * d + 4 * d * i / EDGE


def indices(strip):
    return range(strip, EDGE + 1, len(TABLE["strip"]))


def prepare(star, strip):
    return {
        str(i): [
            endpoint(star, edge(star, i), edge(star + 2, k)) for k in range(EDGE + 1)
        ]
        for i in indices(strip)
    }


def assemble():
    rows, ids = collect("j0651-heat-nodes", TABLE, lambda z: z["sources"] == SOURCES)
    data = []
    for star in TABLE["star"]:
        table = [None] * (EDGE + 1)
        for strip in TABLE["strip"]:
            block = rows[star, strip]["row"]
            if set(block) != set(map(str, indices(strip))):
                raise ValueError("mass strip")
            for key, vals in block.items():
                if len(vals) != EDGE + 1 or table[int(key)] is not None:
                    raise ValueError("radius rows")
                table[int(key)] = vals
        if not all(table):
            raise ArithmeticError("missing mass")
        data.append(table)
    return dict(data=data, inputs=ids)


def padding(lo, hi, M):
    # ceil(U * M2 * dt^2 / 8) where all table values are scaled by U.
    width = hi[1] - lo[0]
    if width < 0:
        raise ValueError("reversed frequency range")
    return -((-M * width**2) // (8 * U * U))


def segment(lo, hi, M):
    err = padding(lo, hi, M)
    return [
        (max(abs(t[2]), abs(t[4])) + err, max(abs(t[3]), abs(t[5])) + err)
        for t in (lo, hi)
    ]


def power(alpha, aa, hh):
    top = 0
    for x in (alpha.a, alpha.b):
        y = U - x
        for a, b in aa:
            re = 3 * U * U + x * a
            im = x * b
            for c, d in hh:
                value = (re + y * c) ** 2 + (im + y * d) ** 2
                top = max(top, value)
    return -((-top) // (16 * U**3))


def required(p, Gmax, low):
    return max(0, U - p, U + ((-p * Gmax) // low))


def lower(need, f1, f2):
    return (
        U * need // (f1 + f2),
        U * max(0, need - f2) // f1,
        U * max(0, need - f1) // f2,
    )


def cells(n, tile, grid, moments):
    i0, j0 = divmod(tile, 8)
    width = n // 8
    stride = EDGE // n
    axes = [s.cells(j, n) for j in range(4)]

    def curves(star, k):
        lo, hi = grid[star][k * stride], grid[star][(k + 1) * stride]
        return [
            segment(hi[j * stride], lo[(j + 1) * stride], moments[star])
            for j in range(n)
        ]

    xs = range(i0 * width, (i0 + 1) * width)
    ys = range(j0 * width, (j0 + 1) * width)
    aa = {i: curves(0, i) for i in xs}
    hh = {j: curves(1, j) for j in ys}
    limits = None
    counts = dict(velocity=0, prompt=0, feedback=0, possible=0)
    for i in xs:
        x = axes[0][i]
        for j in ys:
            y = axes[1][j]
            G, K, fac, alpha = orbit(x, y)
            if K.high < F("606.9") or K.low > F("626.9"):
                counts["velocity"] += n * n
                continue
            if G.a > H.b:
                counts["prompt"] += n * n
                continue
            min_rate = max(G.a, L.a)
            m1 = x.a * min_rate // U
            m2 = y.a * min_rate // U
            terms1 = [(fac * a * a / y).b for a in axes[2]]
            terms2 = [(fac * h * h / x).b for h in axes[3]]
            for ar, f1 in zip(aa[i], terms1, strict=True):
                for hr, f2 in zip(hh[j], terms2, strict=True):
                    p = power(alpha, ar, hr)
                    f = f1 + f2
                    if not (0 < p < U and 0 < f < U):
                        raise ArithmeticError("power or feedback")
                    need = required(p, G.b, L.a)
                    if need > f:
                        counts["feedback"] += 1
                        continue
                    counts["possible"] += 1
                    a, b, c = lower(need, f1, f2)
                    diff = U * (U - p) * (U - f) // (p * f)
                    vals = [
                        a,
                        b,
                        c,
                        diff,
                        m1 * a // U,
                        m2 * a // U,
                        m1 * b // U,
                        m2 * c // U,
                    ]
                    limits = vals if limits is None else list(map(min, limits, vals))
    if sum(counts.values()) != n**4 // 64:
        raise ArithmeticError("incomplete tile")
    return dict(counts=counts, limits=limits)


def evaluate(tile):
    results, ids = collect("j0651-heat-table", {}, lambda z: z["sources"] == SOURCES)
    grid = results[()]["row"]["data"]
    moments = [moment(0), moment(1)]
    out = {str(n): cells(n, tile, grid, moments) for n in LEVELS}
    return dict(table=ids, levels=out)


def lag(row):
    # m * Y * s is already bounded below using the same cell.
    budgets = {}
    for star, (temp, sd) in enumerate(e.TEMPS):
        for kind in ("common", "split"):
            key = kind + ("_secondary" if star else "_primary")
            m = row[key]
            full = {}
            for z in (-2, -1, 0, 1, 2):
                v = F(1) if m == 0 else e.cap(I.raw(m, m), temp + z * sd, I(1)).high
                full[str(z)] = dict(
                    immediate=float(min(1, v)),
                    half=float(min(1, 2 * v)),
                    hidden=1,
                    upper96=I(min(1, v)).b,
                )
            budgets[key] = full
    return budgets


def summarize():
    rows, ids = collect("j0651-heat-cells", TILES, lambda z: z["sources"] == SOURCES)
    table = rows[0,]["row"]["table"]
    if any(v["row"]["table"] != table for v in rows.values()):
        raise ArithmeticError("mixed tables")
    result = {}
    for n in LEVELS:
        blocks = [v["row"]["levels"][str(n)] for v in rows.values()]
        counts = {k: sum(z["counts"][k] for z in blocks) for k in blocks[0]["counts"]}
        if sum(counts.values()) != n**4 or not counts["possible"]:
            raise ArithmeticError("lost known witness or incomplete domain")
        limits = [z["limits"] for z in blocks if z["limits"] is not None]
        lower96 = dict(zip(KEYS, map(min, zip(*limits, strict=True)), strict=True))
        result[str(n)] = dict(
            counts=counts,
            lower96=lower96,
            fractions={k: lower96[k] / U for k in KEYS[:4]},
            lag=lag(lower96),
        )
    return dict(inputs=ids, sources=SOURCES, unit=U, table=table, levels=result)


def tests():
    log = io.StringIO()
    names = [
        __package__ + ".test_energy",
        __package__ + ".test_cover",
        "synthesis.relativity.individual.spin.test_gap",
        "synthesis.relativity.individual.spin.test_modes",
        "synthesis.relativity.individual.spin.test_separation",
        "synthesis.relativity.individual.spin.test_profile",
    ]
    suite = unittest.defaultTestLoader.loadTestsFromNames(names)
    run = unittest.TextTestRunner(stream=log).run(suite)
    if not run.wasSuccessful():
        raise ArithmeticError(log.getvalue())
    return dict(test_count=run.testsRun, modules=names)


if __name__ == "__main__":
    action, *args = sys.argv[1:]
    if action == "score":
        evidence("summary", summarize())
    else:
        par = {}
        if action == "nodes":
            par = dict(star=int(args[0]), strip=int(args[1]))
            row = prepare(**par)
        elif action == "table":
            row = dict(**assemble(), checks=tests())
        elif action == "cells":
            par = dict(tile=int(args[0]))
            row = evaluate(**par)
        else:
            raise ValueError(action)
        evidence("reading", dict(parameters=par, sources=SOURCES, row=row))
    verdict("diagnostic")
