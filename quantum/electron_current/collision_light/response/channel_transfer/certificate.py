"""Exclude a common rotation on the whole circle by exact rational polynomial bounds."""

from fractions import Fraction as F
from math import comb

from ... import readout, records
from . import measurements, transfer


def spectral_polynomials(run, modes, angle):
    """Numerators of 2p intensity and real coherence in the half-angle chart."""
    data = [
        readout.amplitudes(run, 54.4, angle),
        *(readout.amplitudes(m, 54.4, angle, topup=False) for m in modes),
    ]
    intensity = [F(0)] * 5
    coherence = [F(0)] * 5
    for s, weight in enumerate(readout.SPIN_WEIGHTS):
        waves = []
        for orbital in (2, 3):
            f, d, w = [part[orbital][1][s] for part in data]
            waves.append(
                [
                    (F(f.real), F(f.imag)),
                    (2 * F(w.real), 2 * F(w.imag)),
                    (F(f.real) - 2 * F(d.real), F(f.imag) - 2 * F(d.imag)),
                ]
            )
        w = F(data[0][2][0]) * F(weight)
        zero, one = waves
        for i in range(3):
            for j in range(3):

                def dot(a, b):
                    return a[0] * b[0] + a[1] * b[1]

                intensity[i + j] += w * (
                    dot(zero[i], zero[j]) + 2 * dot(one[i], one[j])
                )
                coherence[i + j] += w * dot(one[i], zero[j])
    return intensity, coherence


def inequalities(numerator, denominator, lo, hi):
    return (
        [x - lo * y for x, y in zip(numerator, denominator, strict=True)],
        [hi * y - x for x, y in zip(numerator, denominator, strict=True)],
    )


def bernstein(c):
    """Power coefficients in x to Bernstein coefficients on -1 <= x <= 1."""
    n = len(c) - 1
    d = [
        sum(c[j] * comb(j, i) * (-1) ** (j - i) * 2**i for j in range(i, n + 1))
        for i in range(n + 1)
    ]
    return [
        sum(F(comb(j, i), comb(n, i)) * d[i] for i in range(j + 1))
        for j in range(n + 1)
    ]


def halves(c):
    left, right = [], []
    while c:
        left.append(c[0])
        right.append(c[-1])
        c = [(a + b) / 2 for a, b in zip(c, c[1:])]
    return left, right[::-1]


def exclude(polynomials):
    pending = [(list(map(bernstein, polynomials)), 0)]
    count = depth = 0
    while pending:
        block, level = pending.pop()
        if any(max(c) < 0 for c in block):
            count += 1
            depth = max(level, depth)
        else:
            if level >= 22:
                raise ArithmeticError(
                    "Unexcluded return angle in the two measured bands"
                )
            for child in zip(*(halves(c) for c in block), strict=True):
                pending.append((child, level + 1))
    return dict(excluded_intervals=count, deepest_bisection=depth)


def exclusion():
    run = readout.archive(transfer.TARGET)
    modes = transfer.directions(run)
    cross, _ = spectral_polynomials(run, modes, 20)
    trace, coherence = spectral_polynomials(run, modes, 30)
    p = next(
        r
        for r in records.rows(measurements.HERE / "orbitals.csv")
        if r["angle_deg"] == "20"
    )
    r = next(
        r
        for r in records.rows(readout.DATA / "correlations_2006.csv")
        if r["angle"] == "30" and r["parameter"] == "real"
    )
    p_lo, p_hi = [F(p["p"]) + i * F(p["p_se"]) for i in (-2, 2)]
    r_lo, r_hi = [F(r["value"]) + i * F(r["quoted"]) for i in (-2, 2)]
    # Also allow a small additive readout perturbation in each observable.
    pad = F(1, 10000)
    allowed = [
        *inequalities(cross, (1, 0, 2, 0, 1), p_lo - pad, p_hi + pad),
        *inequalities(coherence, trace, r_lo - pad, r_hi + pad),
    ]
    charts = [exclude(allowed), exclude([c[::-1] for c in allowed])]
    # The unpadded thresholds below identify the branch used for calibration.
    from math import tan

    def photon(a):
        x = tan(a / 2)
        return transfer._poly(coherence, x) / transfer._poly(trace, x)

    return dict(
        p20_band=list(map(float, (p_lo, p_hi))),
        p20_reference=float(p["cco_p"]),
        real30_band=list(map(float, (r_lo, r_hi))),
        real30_reference=float(r["pecs"]),
        additional_absolute_margin=float(pad),
        charts=charts,
        near_zero_minimum_for_2p=transfer.curve(run, 54.4, 20, "two_p", modes).inverse(
            float(p_lo)
        ),
        near_zero_maximum_for_photon=transfer._bisect(
            lambda a: photon(a) - float(r_hi), 0, 0.03
        ),
    )
