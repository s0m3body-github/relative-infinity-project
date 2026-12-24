"""Use the three interior 2f control runs to predict the endpoint 3f readings."""

from dataclasses import replace
from fractions import Fraction as F
from functools import lru_cache

from . import records
from gravity.static_fields.compare_static_gravity import root_bounds
from .model import ROOT_SCALE, certify, radial_tail, support_radius
from .survey import Band, distance_box, norm, normalized_terms, subtotal, survey_limits


@lru_cache(maxsize=12)
def ratio_bounds(power, s=None):
    a = certify(3, 18, s, power).full
    b = certify(2, 18, s, power).full
    return a[0] / b[1], a[1] / b[0]


@lru_cache(maxsize=3)
def ratio_box(power):
    """Bound the ratio after cancelling the same baseline factor in numerator and denominator."""
    low, high = survey_limits()
    step = (high.azimuth_deg - low.azimuth_deg) / 4
    ratios = []
    order = 16
    for i in range(4):
        lo = replace(low, azimuth_deg=low.azimuth_deg + i * step)
        hi = replace(high, azimuth_deg=low.azimuth_deg + (i + 1) * step)
        _, d2 = distance_box(lo, hi)
        dlo, dhi = root_bounds(d2.lo, ROOT_SCALE)[0], root_bounds(d2.hi, ROOT_SCALE)[1]
        amplitudes = []
        for h, radius in ((2, hi.pair_radius), (3, hi.triple_radius)):
            q = support_radius(radius, hi) / (lo.rho * dlo)
            error = dhi * radial_tail(q, order, power)
            value = norm(subtotal(normalized_terms(h, lo, hi, order, power)))
            amplitudes.append(h * Band(value.lo - error, value.hi + error))
        ratios.append(amplitudes[1] / amplitudes[0])
    return min(r.lo for r in ratios), max(r.hi for r in ratios)


def forecasts():
    rows = records.rows("forces.csv")
    training = [
        r
        for r in rows
        if r["harmonic"] == "2" and r["spin_Hz"] in ("5.17", "7.80", "8.55")
    ]
    sigma = [F(r["quoted_pN"]) for r in training]
    weights = [1 / s**2 for s in sigma]
    weights = [w / sum(weights) for w in weights]
    control = sum(w * F(r["force_pN"]) for w, r in zip(weights, training, strict=True))
    # This upper SD holds even if the three calibrated control errors are fully correlated.
    control_sd = sum(w * s for w, s in zip(weights, sigma, strict=True))
    ratios = {p: float(sum(ratio_bounds(p)) / 2) for p in (1, 2, 3)}
    boxes = {p: tuple(map(float, ratio_box(p))) for p in ratios}
    checked = {p: float(control) * k for p, k in ratios.items()}
    ref = float(control) * records.PUBLISHED[3][0] / records.PUBLISHED[2][0]
    for r in rows:
        if r["harmonic"] != "3" or r["spin_Hz"] not in ("4.16", "9.56"):
            continue
        y, e = float(r["force_pN"]), float(r["quoted_pN"])
        result = dict(
            spin_Hz=r["spin_Hz"],
            observed_pN=y,
            quoted_pN=e,
            control_pN=float(control),
            control_max_sd_pN=float(control_sd),
            finite_pN=checked[2],
            finite_minus_observed_pN=checked[2] - y,
            reference_pN=ref,
            reference_minus_observed_pN=ref - y,
            finite_minus_reference_pN=checked[2] - ref,
        )
        for p in ratios:
            result[f"power{p}_ratio"] = ratios[p]
            result[f"power{p}_residual_pN"] = checked[p] - y
            result[f"power{p}_max_residual_sd_pN"] = e + ratios[p] * float(control_sd)
            a, b = boxes[p]
            result[f"power{p}_survey_ratio_low"] = a
            result[f"power{p}_survey_ratio_high"] = b
            distance = max(0.0, a * float(control) - y, y - b * float(control))
            result[f"power{p}_min_abs_errors_over_survey"] = distance / (
                e + b * float(control_sd)
            )
        yield result
