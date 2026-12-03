"""Transfer a single-pulse, instantaneous emission law to the two-pulse measurement."""

import json
from decimal import Decimal as D
from decimal import localcontext
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from statistics import mean

from gravity.static_fields.finite_gravity import rational
from simulator.comparison import Reading, Score, paired_report

DATA = Path(__file__).with_name("emission-data.json")
TAU_FS = 19  # Supplement, absorbed pulse irradiance proportional to sech²(t/tau)


@lru_cache(maxsize=64)
def pair_integral(delay_fs, bins_per_tau=48):
    """Numerical integral of the measured pulse profiles raised to the single-pulse exponent 5/2."""
    if delay_fs < 0 or bins_per_tau <= 0:
        raise ValueError("Supply a nonnegative delay and a positive bin density.")
    with localcontext() as ctx:
        ctx.prec = 40
        s = D(delay_fs) / TAU_FS
        width = s + 48
        bins = int(width * bins_per_tau) + 1
        step = width / bins
        # z = exp(2x); integrate from -24 to s+24 using bin centres.
        z, step_factor, shift = (-48 + step).exp(), (2 * step).exp(), (-2 * s).exp()
        integral = D(0)
        for _ in range(bins):
            delayed = z * shift
            w = 4 * z / (1 + z) ** 2 + 4 * delayed / (1 + delayed) ** 2
            integral += w * w * w.sqrt()
            z *= step_factor
        return integral * step


def overlap_cap(delay_fs):
    """Upper bound on fractional excess over two isolated pulses for all 2 <= p <= 3."""
    s = rational(delay_fs) / TAU_FS
    if s < 0:
        raise ValueError("The pulse separation must be nonnegative.")
    term = total = Q(1)
    for k in range(1, 97):
        term *= 2 * s / k
        total += term
    return 90 * (s + Q(1, 2)) / total


def result():
    data = json.loads(DATA.read_text())
    singles = [(Q(x), Q(y)) for x, y in data["points"]]
    emitted_fractions = [visible / absorbed / 10**9 for absorbed, visible in singles]
    pairs = [(d, Q(y), Q(ref)) for d, y, ref in data["pairs"]]
    near = [r for r in pairs if 90 <= r[0] <= 110]
    far = [r for r in pairs if 250 <= r[0] <= 300]
    near_mean, far_mean = mean(r[1] for r in near), mean(r[1] for r in far)
    near_int = mean(pair_integral(r[0]) for r in near)
    far_int = mean(pair_integral(r[0]) for r in far)
    preprint = [(d, Q(y), Q(ref)) for d, y, ref in data["preprint_pairs"]]
    pre_near = [r for r in preprint if 90 <= r[0] <= 110]
    pre_far = [r for r in preprint if 250 <= r[0] <= 300]
    return {
        "single_points": len(singles),
        "single_absorbed_range_J_m2": (
            min(x for x, y in singles),
            max(x for x, y in singles),
        ),
        "visible_emitted_fraction_range": (
            min(emitted_fractions),
            max(emitted_fractions),
        ),
        "common_absolute_scale_uncertainty_factor": 10,
        "near_delays_fs": [r[0] for r in near],
        "far_delays_fs": [r[0] for r in far],
        "near_nJ_m2": near_mean,
        "far_nJ_m2": far_mean,
        "observed_contrast": near_mean / far_mean - 1,
        "within_window_span": (
            min(r[1] for r in near) / max(r[1] for r in far) - 1,
            max(r[1] for r in near) / min(r[1] for r in far) - 1,
        ),
        "instant_contrast": Q(near_int / far_int - 1),
        # A half-fs graphical rounding margin. The denominator is >= two isolated pulses.
        "instant_family_upper": mean(overlap_cap(r[0] - Q(1, 2)) for r in near),
        "two_temperature_contrast": mean(r[2] for r in near) / mean(r[2] for r in far)
        - 1,
        "preprint_observed_contrast": mean(r[1] for r in pre_near)
        / mean(r[1] for r in pre_far)
        - 1,
        "preprint_two_temperature_contrast": mean(r[2] for r in pre_near)
        / mean(r[2] for r in pre_far)
        - 1,
    }


def report():
    res = result()
    observed = 100 * res["observed_contrast"]
    low, high = res["within_window_span"]

    def score(p):
        return Score(
            [float(100 * p)],
            low <= p <= high,
            {"residual_percentage_points": float(100 * p - observed)},
        )

    out = paired_report(
        "graphene-pulse-pair-emission",
        "https://doi.org/10.1103/PhysRevLett.105.127404",
        "Near/far emission contrast inside the observed range of positive-delay point ratios in the two windows. This measures agreement with the plotted trace.",
        "Published two-temperature emission curve, common amplitude cancels",
        "percent extra visible emission",
        [
            Reading(
                "90–110 fs versus 250–300 fs, folded Fig. 3 trace",
                float(observed),
                None,
            )
        ],
        score(res["instant_contrast"]),
        score(res["two_temperature_contrast"]),
        family="Graphene hot-carrier emission",
    )
    out.update(
        within_window_span_percent=[float(100 * x) for x in (low, high)],
        instantaneous_family_upper_percent=float(100 * res["instant_family_upper"]),
        calibration="Fig. 1b fixes single-pulse exponent 2.5. Autocorrelation gives 19 fs in the paper's sech-squared pulse model. Fig. 3 uses two 0.17 J/m² pulses; each folded delay appears once.",
        reference_calibration="Lui et al. fitted the electron–optical-phonon coupling to their dataset. The 20.10% contrast is read from their published curve. Its common amplitude factor cancels in the ratio.",
        uncertainty_kind="The authors report a factor of ten in absolute emission calibration and give no pointwise standard errors for this trace. The in-trace ratio cancels a common gain.",
    )
    return out


if __name__ == "__main__":
    print(
        json.dumps(
            {"measurement": report(), "calculation": result()}, default=str, indent=2
        )
    )
