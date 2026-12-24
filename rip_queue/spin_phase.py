"""Independent singlet and triplet phase distributions for the hydrogen 2s exit."""

from fractions import Fraction as F
from math import cos, inf, isqrt, nextafter, pi, sin
import sys

from scipy.optimize import linprog
from quantum.electron_current.collision_light import readout
from quantum.electron_current.collision_light.response.angular_exchange import primary
from quantum.electron_current.collision_light.response.distorted_return import (
    band_phase,
)
from .phase_distribution import minimum_two_s
from .science import evidence, verdict, williams_detector


def inside(point, cuts):
    p = tuple(map(F, point))
    return all(
        x * x + y * y <= 1 for x, y in zip(p[::2], p[1::2], strict=True)
    ) and all(
        F(a) + sum(F(b) * x for b, x in zip(v, p, strict=True)) >= 0 for a, *v in cuts
    )


def upper_bound(objective, cuts, multipliers):
    """Support of independent unit disks after adding nonnegative multiples of the cuts."""
    coeff = list(map(F, objective))
    for row, w in zip(cuts, multipliers, strict=True):
        if w < 0:
            raise ValueError("A negative multiplier invalidates the upper bound")
        coeff = [a + F(w) * F(b) for a, b in zip(coeff, row, strict=True)]
    upper = coeff[0]
    denominator = 10**24
    for x, y in zip(coeff[1::2], coeff[2::2], strict=True):
        sq = (x * x + y * y) * denominator**2
        upper += F(isqrt(sq.numerator // sq.denominator) + 1, denominator)
    return upper


def two_s_coefficients(packet, angle):
    early, through, full = [
        readout.amplitudes(packet, 54.4, angle, lmax=j)[1] for j in (4, 16, 112)
    ]
    components = []
    for spin, weight in enumerate(readout.SPIN_WEIGHTS):
        band = through[1][spin] - early[1][spin]
        components.append(
            band_phase.intensity(full[1][spin] - band, band, full[0] * weight)
        )
    (a, b, c), (d, e, f) = components
    original = readout.intensities(packet, 54.4, angle)["two_s"]
    if abs(a + d + b + e - original) > 1e-12:
        raise ArithmeticError("Spin decomposition changed the coherent 2s detector")
    return (F(a) + F(d), F(b), F(c), F(e), F(f))


def window(row, low, high):
    a, *v = row
    return [(a - low, *v), (high - a, *(-b for b in v))]


def certify(objective, cuts, required, ceiling):
    # Linear programs only propose multipliers and a witness. Final decisions use
    # rational arithmetic on the two physical disks and the original count bands.
    directions = []
    for i in range(128):
        t = 2 * pi * i / 128
        directions.extend([(cos(t), sin(t), 0, 0), (0, 0, cos(t), sin(t))])

    def conditions(rows):
        return [[float(-b) for b in row[1:]] for row in rows], [
            float(row[0]) for row in rows
        ]

    A, rhs = conditions(cuts)
    relaxation = linprog(
        [-float(b) for b in objective[1:]],
        A_ub=A + directions,
        b_ub=rhs + [1] * len(directions),
        bounds=[(None, None)] * 4,
    )

    def weights(solution):
        if not solution.success:
            return [0.0] * len(cuts)
        return [max(0.0, -float(m)) for m in solution.ineqlin.marginals[: len(cuts)]]

    multipliers = weights(relaxation)
    upper = upper_bound(objective, cuts, multipliers)
    control_weights = [0.0] * len(cuts)
    if not relaxation.success:
        # If both controls cannot hold, a nonnegative sum of their lower
        # margins can be negative even at its maximum over both spin disks.
        slack = linprog(
            [0, 0, 0, 0, -1],
            A_ub=[[*v, 1] for v in A] + [[*v, 0] for v in directions],
            b_ub=rhs + [1] * len(directions),
            bounds=[(None, None)] * 5,
        )
        control_weights = weights(slack)
    controls_excluded = upper_bound([0] * 5, cuts, control_weights) < 0
    constraints = cuts + window(objective, required, ceiling)
    A, rhs = conditions(constraints)
    trial = linprog(
        [0, 0, 0, 0, -1],
        A_ub=[[*v, 1] for v in A + directions],
        b_ub=rhs + [cos(pi / 128)] * len(directions),
        bounds=[(None, None)] * 5,
    )
    witness = None
    if trial.success:
        proposed = list(map(float, trial.x[:4]))
        if inside(proposed, constraints):
            witness = proposed
    return dict(
        upper=nextafter(float(upper), inf),
        multipliers=multipliers,
        control_multipliers=control_weights,
        controls_excluded=controls_excluded,
        excluded=controls_excluded or upper < required,
        two_s_witness=witness,
    )


def run(model):
    from .target_response import collision_packet

    if model in ("34", "36"):
        packet, strength = williams_detector(int(model))
        hashes = {}
    else:
        packet, _, hashes = collision_packet(model)
        strength = 0.0
    total = next(r for r in primary.points("summed") if r.angle == 100)
    ratio, width, _ = band_phase.ratio_rows()[100]
    total_range = [
        F(str(total.observed)) + sign * F(str(total.two_sd)) for sign in (-1, 1)
    ]
    ratio_range = [F(str(ratio)) + sign * F(str(width)) for sign in (-1, 1)]
    required, ceiling = map(minimum_two_s, total_range, ratio_range)
    coeff = {a: two_s_coefficients(packet, a) for a in (20, 70, 100)}
    cuts = []
    for r in primary.points("orbitals"):
        if r.label == "2s method 2" and r.angle in (20, 70):
            m, w = F(str(r.observed)), F(str(r.two_sd))
            cuts.extend(window(coeff[r.angle], m - w, m + w))
    if len(cuts) != 4:
        raise ValueError("Both original signed 2s control windows are required")
    result = certify(coeff[100], cuts, required, ceiling)
    evidence(
        "spin-phase",
        dict(
            model=model,
            strength=strength,
            inputs=hashes,
            coefficients={k: list(map(str, v)) for k, v in coeff.items()},
            constraints=[list(map(str, v)) for v in cuts],
            required_interval=list(map(str, (required, ceiling))),
            **result,
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run(sys.argv[1])
