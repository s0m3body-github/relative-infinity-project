"""Use the nested rotation calculation for the spin reservoir of both J0651 stars."""

from itertools import product
import json
import sys
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.progress import report
from rip_queue.science import evidence, verdict
from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure import modes
from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.overlap import (
    interior,
)
from ..parity import binary as b
from . import rotation as spin

SIZES = (256, 1024, 4096)
MATERIAL = ("common", "577", "581", "582")
PRINCIPAL = ("gr", "junction-rms", "junction-spectrum")


def inputs():
    rows = {}
    for path in sorted(b.RESULTS.glob("*-geometry.json")):
        y = json.loads(path.read_bytes())["best"]
        rows[path.stem.removesuffix("-geometry")] = b.geometry(
            y["theta"][9], y["k2"], *y["theta"][:3]
        )
    for key in b.GEMINI:
        for name, state in b.optical(key):
            rows[key + "/" + name] = state
    return list(rows), np.array(list(rows.values()))


def stellar(key, n):
    x = (np.arange(n) + 0.5) / n
    if key == "secondary":
        rho = modes.background()(x)[0]
    else:
        star = interior.mesa(b.c.orbits.HERE / "data" / f"mesa-{key}.csv")
        rho = star.fields(x)[0]
    shell = 4 * np.pi * x * x * rho / n
    total = shell.sum()
    mass = np.cumsum(shell) / total
    base = (2 / 3) * np.dot(x * x, shell) / total
    return dict(
        radius=x.tolist(),
        mass=mass.tolist(),
        unit=[1.0] * n,
        base=float(base),
        integral=float(total),
        archive=b.c.orbits.load(key)[0],
    )


def inertia(star, c, law):
    state = spin.solve(star["radius"], [c * v for v in star["mass"]], star["unit"], law)
    return state.flux[-1] / c


def evaluate(material, law, n, ids, rows):
    stars = [stellar(k, n) for k in b.MATERIAL[material]]
    rates, old = b.power(rows, material)
    x, y, a, d, i = rows.T
    axis = (b.ec.T_SUN * (x + y) * (b.P / (2 * np.pi)) ** 2) ** (
        1 / 3
    ) / b.ec.R_SUN_SECONDS
    k1 = (
        299792.458
        * np.sin(np.deg2rad(i))
        * 2
        * np.pi
        * axis
        * b.ec.R_SUN_SECONDS
        / b.P
        * y
        / (x + y)
    )
    good = (abs(k1 - 616.9) <= 10) & (abs(k1 - 616.6) <= 27.8) & (abs(i - 84.4) <= 4.6)
    for box in b.CAL.values():
        values, sd = np.array(box).T
        good &= (abs(rows[:, :4] - values) <= 2 * sd).all(axis=1)
    corrected = np.zeros(len(rows))
    raw = corrected.copy()
    for pos, (m, other, radius, s) in enumerate(zip((x, y), (y, x), (a, d), stars)):
        compact = m * b.ec.T_SUN / (radius * b.ec.R_SUN_SECONDS)
        for j, c in enumerate(compact.tolist()):
            val = inertia(s, c, law)
            coeff = 3 * (radius[j] / axis[j]) ** 2 * (m[j] + other[j]) / other[j]
            raw[j] += coeff * val
            # Keep the independent Newtonian inertia calibration fixed at C -> 0.
            corrected[j] += coeff * val * s["archive"] / s["base"]
            if j % 64 == 0:
                report(pos * len(rows) + j, 2 * len(rows), "stellar interiors")
    report(2 * len(rows), 2 * len(rows), "stellar interiors")
    if min(corrected) <= 0 or max(corrected) >= 1:
        raise ArithmeticError("feedback")
    eight, eleven = b.calibrations()
    lo = max(b.interval(eight)[0], b.survey()[0])
    hi = min(b.interval(eight)[1], b.survey()[1])

    def windows(f):
        lower = np.maximum(
            0, np.maximum.reduce([(1 - rates[k] / hi) / f for k in PRINCIPAL])
        )
        upper = np.minimum(
            1, np.minimum.reduce([(1 - rates[k] / lo) / f for k in PRINCIPAL])
        )
        return lower, upper

    left, right = windows(corrected)
    l0, h0 = windows(old)
    named = {}
    for j, key in enumerate(ids):
        if "/" in key:
            continue
        scores = {}
        for k, r in rates.items():
            value = r[j] / (1 - corrected[j])
            rec = dict(
                synchronous=float(value),
                change=float(value - r[j] / (1 - old[j])),
                survey_signed=float(value - sum(b.survey()) / 2),
            )
            for name, cal in (("eight", eight), ("eleven", eleven)):
                z = b.ec.evaluate(cal, float(value) * 1e-12, 0)
                rec[name] = dict(
                    square=z["joint_square"],
                    limit=z["threshold"],
                    signed_s=z["residuals_s"],
                )
            scores[k] = rec
        named[key] = dict(
            geometry=rows[j].tolist(),
            linked=bool(good[j]),
            scores=scores,
            common_spin=(
                [float(left[j]), float(right[j])] if left[j] <= right[j] else None
            ),
        )

    def change(u, v):
        return max(float(max(abs(r / (1 - u) - r / (1 - v)))) for r in rates.values())

    return dict(
        material=material,
        law=law,
        n=n,
        named=named,
        shapes=[{k: s[k] for k in ("base", "integral", "archive")} for s in stars],
        max_change=change(corrected, old),
        unnormalized_change=change(raw, old),
        changed=[
            ids[j] for j in np.flatnonzero(good & ((left <= right) != (l0 <= h0)))
        ],
        ids=ids,
        old=old.tolist(),
        feedback=corrected.tolist(),
        linked=good.tolist(),
        low=left.tolist(),
        high=right.tolist(),
    )


def reduce(packets):
    data = {}
    for p, f in packets:
        a = f["star.json"]
        key = tuple(p[k] for k in ("material", "law", "n"))
        if any(a[k] != v for k, v in p.items()) or key in data:
            raise ValueError("settings")
        data[key] = a
    if set(data) != set(product(MATERIAL, spin.LAWS, SIZES)):
        raise ValueError("incomplete")
    out = {}
    for m, l in product(MATERIAL, spin.LAWS):
        group = [data[m, l, n] for n in SIZES]
        fine = group[-1]
        if any(v["ids"] != fine["ids"] for v in group):
            raise ValueError("input order")
        out[m + "/" + l] = dict(
            max_change=[g["max_change"] for g in group],
            unnormalized_change=[g["unnormalized_change"] for g in group],
            max_feedback_difference=[
                float(max(abs(np.subtract(v["feedback"], fine["feedback"]))))
                for v in group[:-1]
            ],
            changes=fine["changed"],
            named=fine["named"],
        )
    return out


def main(action, *args):
    if action == "solve":
        evidence("star", evaluate(*args[:2], int(args[2]), *inputs()))
    elif action == "score":
        packets, hashes = parents("motion-star")
        evidence("comparison", dict(results=reduce(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main(*sys.argv[1:])
