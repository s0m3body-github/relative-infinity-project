"""Bound two coherent phase contributions over one three-dimensional survey ball."""

from collections import defaultdict
from functools import cache
from math import comb, factorial, fsum, hypot, sin

from .. import phase, records
from .trajectories import ANGLE


CASES = {
    "upper-431": (0.043118634, "upper"),
    "upper-895": (0.089483193, "upper"),
    "wide-control": (-0.002758772, "wide"),
    "upper-control": (-0.002758772, "upper"),
}
D = records.POSITION_SE


def partitions(n):
    for i in range(n + 1):
        for j in range(n - i + 1):
            yield i, j, n - i - j, comb(n, i) * comb(n - i, j)


@cache
def cosine_mean(n):
    def sinc(x):
        return sin(x) / x if x else 1.0

    return fsum(comb(n, k) * sinc((n - 2 * k) * ANGLE) for k in range(n + 1)) / 2**n


@cache
def expansion():
    """Legendre polynomial coefficients averaged analytically over the sector angle."""
    polys = defaultdict(lambda: defaultdict(float))
    for order in range(5):
        for l in range(order // 2 + 1):
            p = order - 2 * l
            legendre = (
                (-1) ** l
                * factorial(2 * order - 2 * l)
                / (2**order * factorial(l) * factorial(order - l) * factorial(p))
            )
            for i, j, z, mult in partitions(p):
                if j % 2:
                    continue
                angle = fsum(
                    (-1) ** k * comb(j // 2, k) * cosine_mean(i + 2 * k) for k in range(j // 2 + 1)
                )
                for a, b, c, mult2 in partitions(l):
                    powers = i + 2 * a, j + 2 * b, z + 2 * c
                    polys[powers][i + j, z, l] += legendre * mult * angle * mult2
    return {key: tuple(value.items()) for key, value in polys.items()}


def enclosure(coefficients, gain, scalar_error, angular_error):
    terms = {tuple(p): k + gain * q for p, k, q in coefficients}
    centre = terms[0, 0, 0]
    linear = hypot(*(terms.get(p, 0.0) for p in ((1, 0, 0), (0, 1, 0), (0, 0, 1))))
    higher = fsum(abs(v) for p, v in terms.items() if sum(p) > 1)
    span = linear + higher + scalar_error + abs(gain) * angular_error
    return [centre - span, centre + span]


def split_test(falling, rising, control_key="wide_control"):
    """Monotonicity at each physical placement extends a signed exclusion to a half-line."""
    split = 0.18
    bounds = []
    for row in (falling, rising):
        coeff = row["coefficients"]
        err = row["directional_error_rad"]
        slope = enclosure([[p, 0.0, q] for p, _, q in coeff], 1.0, 0.0, err)
        at_split = enclosure(coeff, split, row["scalar_error_rad"], err)
        ceiling = row["observed"] + 2 * row["statistical_se"]
        bounds.append(
            dict(
                slope=slope,
                phase_at_split_rad=at_split,
                measured_ceiling_rad=ceiling,
                lower_minus_ceiling_rad=at_split[0] - ceiling,
            )
        )
    excluded = bounds[0]["slope"][1] < 0 < bounds[1]["slope"][0] and all(
        b["lower_minus_ceiling_rad"] > 0 for b in bounds
    )
    return dict(
        split=split, upper_431=bounds[0], excluded_all_real_gains=excluded, **{control_key: bounds[1]}
    )


def bound(case, resolution):
    import numpy as np

    h, channel = CASES[case]
    nt, nr, ny = {"coarse": (512, 2, 2), "fine": (1024, 4, 4)}[resolution]
    mass_phase = phase.RECOIL_MASS * phase.G * phase.MASS / phase.HBAR
    wt, half, centre, baseline = np.array(list(phase.time_samples(h, nt))).T
    scale = 13 if channel == "upper" else 1
    if channel == "upper":
        centre = centre + half
    a, b = centre + half / scale, centre - half / scale
    z = np.concatenate((a, b, a - baseline, b - baseline))
    weight = -scale * mass_phase * np.concatenate((wt, -wt, -wt, wt))
    nodes, wy = np.array(phase.gauss4(-phase.HEIGHT / 2, phase.HEIGHT / 2, ny)).T
    # The last two rows are the end faces in the height antiderivative of P2/d.
    s = z[None, :] - np.r_[nodes, -phase.HEIGHT / 2, phase.HEIGHT / 2][:, None]
    primitives = {p for terms in expansion().values() for p, _ in terms}
    integrals = {p: np.zeros(3) for p in primitives}
    for radius, wr in phase.gauss4(phase.INNER, phase.OUTER, nr):
        inv2 = 1 / (s * s + radius * radius)
        kernel = np.sqrt(inv2) * weight * (2 * radius * wr / (phase.OUTER**2 - phase.INNER**2))
        radial = D * radius * inv2
        vertical = -D * s * inv2
        norm2 = D**2 * inv2
        for p, m, l in primitives:
            term = kernel * radial**p * vertical**m * norm2**l
            total = term.sum(axis=1)
            bulk = wy @ total[:-2] / phase.HEIGHT
            faces = -1.5 / phase.HEIGHT
            endpoint = faces * (term[-2] @ s[-2] - term[-1] @ s[-1])
            shifted_z = faces * D * (total[-2] - total[-1])
            integrals[p, m, l] += (bulk, endpoint, shifted_z)
    polys = defaultdict(lambda: [0.0, 0.0])
    for (i, j, k), terms in expansion().items():
        bulk, endpoint, shifted_z = sum(weight * integrals[p] for p, weight in terms)
        polys[i, j, k][0] += float(bulk)
        polys[i, j, k][1] += float(bulk + endpoint)
        polys[i, j, k + 1][1] += float(shifted_z)
    coeff = [[list(p), *terms] for p, terms in sorted(polys.items())]
    w = 4 * 2 * phase.T * scale * mass_phase
    t = D / phase.INNER
    tail_factor = w * t**5 / (1 - t)
    k_tail = tail_factor / phase.INNER
    q_tail = k_tail + tail_factor * 3 * (1 + t) / phase.HEIGHT
    clearance = phase.INNER - D
    time_radius = 0.003
    speed = phase.GRAVITY * (phase.T + abs(phase.APEX_DELAY)) + 30 * phase.RECOIL
    assert time_radius * (speed + phase.GRAVITY * time_radius / 2) < clearance / 2
    gauss = (
        w
        * 8
        / clearance
        * factorial(4) ** 4
        / (9 * factorial(8) ** 2)
        * (
            (phase.T / nt / time_radius) ** 8
            + ((phase.OUTER - phase.INNER) / nr / (clearance / 5)) ** 8
            + (phase.HEIGHT / ny / (clearance / 2)) ** 8
        )
    )
    arithmetic = 0.00001
    ke, qe = k_tail + gauss + arithmetic, q_tail + gauss + arithmetic
    r = next(
        r for r in records.calibrated_settings() if (r["height"], r["channel"]) == (h, channel)
    )
    return dict(
        case=case,
        height_m=h,
        channel=channel,
        placement_radius_m=D,
        mesh=[nt, nr, ny],
        coefficients=coeff,
        scalar_error_rad=ke,
        directional_error_rad=qe,
        series_tails_rad=[k_tail, q_tail],
        quadrature_bound_rad=gauss,
        assumed_arithmetic_allowance_rad=arithmetic,
        observed=r["observed"],
        statistical_se=r["se"],
        published_band_rad=r["trace"],
        forecasts={str(g): enclosure(coeff, g, ke, qe) for g in (0.0, 0.05, 0.10, 0.14)},
    )
