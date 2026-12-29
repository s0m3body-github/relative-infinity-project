"""Numerical challenges to two candidate selections. No global proof is claimed."""

import json
import numpy as np
from scipy.optimize import differential_evolution
from . import ceiling as c

MODES = ("broad", "tweak")
CASES = ("local", "change", "entangled", "balanced", "biased", "product")

C = c.CLUSTER * 2


def g(t, mode):
    a = 1 / np.sqrt(2)
    if mode == "rational":
        return 2 * a * t / (0.5 + t * t)
    if mode == "clip":
        return np.clip(t / 0.6, -1.0, 1.0)
    slope, curv = {"broad": (2.1, 1.3), "tweak": (1.9, 1.1)}[mode]
    z = np.abs(t) / a
    return np.sign(t) * (
        1
        - (
            np.maximum(z - 1, 0) ** 2 * curv / 2
            + np.maximum(1 - z, 0) ** 2 * (1 + (2 - slope * a) * z)
        )
    )


def local(u, mode):
    """Candidate CHSH value, in Schmidt coordinates for a pure real BC state."""
    k, b0, b1, c0, c1 = u

    def term(b, c):
        x = np.cos(b) * np.cos(c)
        y = np.sin(b) * np.sin(c)
        return x + k * y - C * k * g(y + k * x, mode)

    return term(b0, c0) + term(b0, c1) + term(b1, c0) - term(b1, c1)


def change(u, mode):
    """Trace-norm bound for one two-setting early qubit, in units of C/2."""
    # Condition on F = +/- and optimize the commuting K labels by trace norms.
    p, rp, ap, rn, an, angle = u

    def observable(a):
        sp = rp * np.cos(ap - a)
        sn = rn * np.cos(an - a)

        def output(sign):
            x = p * (1 + sign * sp)
            y = (1 - p) * (1 + sign * sn)
            return g((x - y) / np.maximum(x + y, 1e-16), mode)

        plus, minus = output(1), output(-1)
        return (plus + minus) / 2, (plus - minus) / 2

    v, f = observable(0)
    w, h = observable(angle)
    t = v - w
    x = f - h * np.cos(angle)
    y = -h * np.sin(angle)

    def norm(r, a):
        tr = t + r * (x * np.cos(a) + y * np.sin(a))
        return np.sqrt(
            np.maximum(
                tr * tr + (1 - r * r) * np.maximum(0.0, x * x + y * y - t * t), 0.0
            )
        )

    return p * norm(rp, ap) + (1 - p) * norm(rn, an)


def search(part, seeds=range(8, 20)):
    """Maximize one necessary check for this proposed proof strategy."""
    f, mode = part.split("-")
    if f not in CASES or mode not in MODES:
        raise ValueError(part)
    angle = (-np.pi, np.pi)
    unit = (0.0, 1.0)
    is_local = f in ("local", "product", "entangled")
    bounds = (
        [unit] + [angle] * 4
        if is_local
        else [unit, unit, angle, unit, angle, (0.0, np.pi / 2)]
    )
    if f == "entangled":
        bounds = [(1, 1), (0.0, 0.0)] + [angle] * 3
    if f == "balanced":
        bounds[0] = (0.5, 0.5)
    if f == "biased":
        bounds[0] = (0.05, 0.46)
    if f == "product":
        bounds[0] = (0.001, 0.6)
    func = local if is_local else change
    rows = []
    for seed in seeds:
        result = differential_evolution(
            lambda u: -func(u, mode),
            bounds,
            seed=seed,
            tol=1e-11,
            maxiter=360,
            vectorized=True,
            updating="deferred",
            popsize=24,
        )
        rows.append(dict(value=float(-result.fun), point=result.x.tolist()))
    best = max(rows, key=lambda x: x["value"])
    return dict(best=best, excess=best["value"] - (2 if is_local else 1), flags=[])


if __name__ == "__main__":
    print(
        json.dumps(
            {
                tag: search(tag)
                for tag in (case + "-" + mode for case in CASES for mode in MODES)
            },
            indent=2,
        )
    )
