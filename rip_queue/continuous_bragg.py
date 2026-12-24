"""Enclose the shared Stanford position test between sampled Bragg timings."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter()

import argparse
from math import pi, sin
from pathlib import Path
import numpy as np
from foundations.five_dimensional_model.clock_and_fall.ring.timing import (
    bragg_paths as bp,
    return_phases as ph,
)
from .data import save, sha
from .g_return import jsonable

phase = bp.phase
N, SPATIAL = 512, 3
H = ph.HEIGHT
STEP = 0.00025
X = -8.0 + STEP * np.arange(36001)
SCALE = np.array([13.0, 1.0])


def clearance():
    return phase.INNER - bp.records.POSITION_SE


def kernel():
    """Azimuthal averages of the first four terms of the Newton potential."""
    out = np.zeros((len(X), 13))
    angle = 85 * pi / 180
    c = sin(angle) / angle
    c2 = 0.5 + sin(2 * angle) / (4 * angle)
    c3 = (3 * sin(angle) + sin(3 * angle) / 3) / (4 * angle)
    d = bp.records.POSITION_SE
    for r, wr in phase.gauss4(phase.INNER, phase.OUTER, SPATIAL):
        for y, wy in phase.gauss4(-phase.HEIGHT / 2, phase.HEIGHT / 2, SPATIAL):
            ws = 2 * r * wr * wy / ((phase.OUTER**2 - phase.INNER**2) * phase.HEIGHT)
            inv = 1 / (r * r + (y - X) ** 2)
            x, b, q = d * r * inv, d * (y - X) * inv, d * d * inv
            values = [
                np.ones_like(x),
                x * c,
                b,
                (3 * x * x * c2 - q) / 2,
                (3 * x * x * (1 - c2) - q) / 2,
                (3 * b * b - q) / 2,
                3 * x * b * c,
                (5 * x**3 * c3 - 3 * q * x * c) / 2,
                7.5 * x**3 * (c - c3),
                (15 * x * x * b * c2 - 3 * q * b) / 2,
                (15 * x * x * b * (1 - c2) - 3 * q * b) / 2,
                (15 * x * b * b * c - 3 * q * x * c) / 2,
                (5 * b**3 - 3 * q * b) / 2,
            ]
            out += (np.array(values) * (ws * np.sqrt(inv))).T
    return out


def stencil(z):
    u = (z - X[0]) / STEP
    i = np.floor(u).astype(int)
    if i.min() < 1 or i.max() + 2 >= len(X):
        raise ValueError("Outside axial interpolation table")
    s = u - i
    return (
        np.array([i - 1, i, i + 1, i + 2]),
        np.array(
            [
                -s * (s - 1) * (s - 2) / 6,
                (s + 1) * (s - 1) * (s - 2) / 2,
                -(s + 1) * s * (s - 2) / 2,
                (s + 1) * s * (s - 1) / 6,
            ]
        ),
    )


def integrated(paths, base, table):
    arms, w, _ = paths
    result = []
    for arm in (arms[1], arms[0]):
        ids, weights = stencil(arm + H - base)
        charges = weights * np.stack((w, -w))
        # Sum coincident table nodes before applying the 13 potential coefficients.
        indices = ids.ravel()
        i = indices.min()
        accum = np.bincount(indices - i, weights=charges.ravel())
        result.append(accum @ table[i : i + len(accum)])
    return np.array(result)


def point(paths, base, table):
    return (
        -ph.MASS_PHASE
        * SCALE[:, None]
        * (integrated(paths, 0.0, table) - integrated(paths, base, table))
    )


def curvature():
    """Absolute second derivative bounds per unit scale, in seconds and metres."""
    b, v = clearance(), phase.RECOIL
    speed = (4 * sum(range(1, 26)) + 4) * v
    kinks = (4 * sum(i * i for i in range(1, 26)) + 4) * v
    kick = 4 * ph.MASS_PHASE * (2 * phase.T * 2 * speed**2 / b**3 + kinks / b**2)
    base = 2 * ph.MASS_PHASE * 2 * phase.T * 2 / b**3
    return kick, base


def uncertainty(step_k, step_b):
    # Bound interpolation of the exact shifted potential, then add the
    # tail of the spatial series times the four-point Lebesgue bound.
    geo = bp.flight(0.0, N)
    _, terms = ph.placement_prefixes(
        N, SPATIAL, H, "wide", samples=(geo[1], *(geo[0][0] + H), 0.24)
    )
    terms.pop("interpolation_bound_rad")
    terms["series_error_rad"] *= 1.25
    terms["table_error_rad"] = (
        8 * phase.T * ph.MASS_PHASE * 0.5625 * STEP**4 / clearance() ** 5
    )
    ck, cb = curvature()
    terms["kick_rad"] = ck * step_k**2 / 8
    terms["baseline_rad"] = cb * step_b**2 / 8
    return terms


def study(out, nk=60, nb=72, max_kick=0.003, max_base=0.276):
    kicks = np.linspace(0.0, max_kick, nk + 1)
    bases = np.linspace(0.240, max_base, nb + 1)
    if phase.APEX_DELAY - 26 * phase.RECOIL / phase.GRAVITY <= 25 * kicks[-1]:
        raise ArithmeticError("Apex overlaps a kick train")
    terms = uncertainty(kicks[1], bases[1] - bases[0])
    rows = {
        r["channel"]: r for r in bp.records.calibrated_settings() if r["height"] == H
    }
    obs, stat = [
        np.array([rows[c][k] for c in ("upper", "wide")]) for k in ("observed", "se")
    ]
    table = kernel()
    co = np.zeros((len(kicks), len(bases), 2, 13))
    for k, dt in enumerate(kicks):
        paths = bp.flight(dt, N)
        main = integrated(paths, 0.0, table)
        for i, base in enumerate(bases):
            co[k, i] = (
                -ph.MASS_PHASE
                * SCALE[:, None]
                * (main - integrated(paths, base, table))
            )
    normalized = co / stat[:, None]
    normalized[:, :, :, 0] -= obs / stat
    errors = SCALE * sum(terms.values()) / stat
    # A *single* contrast at all four corners of each rectangle.
    lower = np.full((nk, nb), -np.inf)
    weight = np.zeros_like(lower)
    for a in np.linspace(0.0, 1.0, 101):
        w = np.array([a, a - 1])
        z = normalized[:, :, 0] * w[0] + normalized[:, :, 1] * w[1]
        r = z[:, :, 0] - ph.ball_span(z.transpose(2, 0, 1)) - abs(w) @ errors
        bound = np.minimum.reduce([r[:-1, :-1], r[1:, :-1], r[:-1, 1:], r[1:, 1:]])
        weight[bound > lower] = a
        lower = np.maximum(lower, bound)
    worst = np.unravel_index(lower.argmin(), lower.shape)
    result = dict(
        kicks_s=kicks,
        baselines_m=bases,
        errors_per_unit_scale=terms,
        arithmetic_scaled=True,
        errors_per_channel_in_stat=errors,
        observed=obs,
        stat=stat,
        weight_upper=weight,
        lower_bounds=lower,
        minimum=lower.min(),
        unresolved=int(np.sum(lower <= 2)),
        worst=list(map(int, worst)),
        code=sha(__file__),
        n=N,
        spatial=SPATIAL,
    )
    out.parent.mkdir(exist_ok=True, parents=True)
    save(out, jsonable(result))
    np.savez_compressed(out.with_suffix(".npz"), coefficients=co)
    print(terms, errors, lower.min(), worst, "unresolved", result["unresolved"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--nk", type=int, default=60)
    parser.add_argument("--nb", type=int, default=72)
    parser.add_argument("--max-kick", type=float, default=0.003)
    parser.add_argument("--max-base", type=float, default=0.276)
    study(**vars(parser.parse_args()))
