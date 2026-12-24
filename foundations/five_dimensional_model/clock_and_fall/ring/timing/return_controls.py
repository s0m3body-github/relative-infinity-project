"""Use two Stanford readings alone, and apply the original pointwise test at 8.95 cm."""

from math import factorial, hypot, sqrt

import numpy as np

from gravity.tungsten_phase import apparatus as a
from .. import phase, records
from . import phase_memory as memory
from . import return_phases as trace


def centre_errors(nt, spatial, scale):
    # For a complex displacement of norm <= b/4 from a real vector of length R>=b,
    # |R_complex.R_complex| >= (1-1/2-1/16)R². Thus |K|<2/b, |grad K|<8/b².
    b, d = phase.INNER, records.POSITION_SE
    vr = phase.GRAVITY * (phase.T + abs(phase.APEX_DELAY)) + 30 * phase.RECOIL
    time_radius = 0.0015
    assert time_radius * (vr + phase.GRAVITY * time_radius / 2) < b / 4
    radius = b / 4
    total = 4 * 2 * phase.T * scale * trace.MASS_PHASE
    rel = (
        factorial(4) ** 4
        / (9 * factorial(8) ** 2)
        * (
            (phase.T / nt / time_radius) ** 8
            + (phase.HEIGHT / spatial / radius) ** 8
            + 2
            * (phase.OUTER + radius)
            / (phase.OUTER + phase.INNER)
            * ((phase.OUTER - phase.INNER) / spatial / radius) ** 8
        )
    )
    curvature = 4 * scale * trace.MASS_PHASE * vr * (phase.T / nt) ** 2 / 8
    # The real-space Hessian of 1/R has operator norm 2/R³.
    return (
        total * 2 / b * rel + curvature / b**2 + trace.ARITHMETIC,
        sqrt(2) * (total * d * 8 / b**2 * rel + trace.ARITHMETIC)
        + curvature * 2 * d / b**3,
    )


def controls(resolution):
    nt, nr, nft, disk = trace.MESHES[resolution]
    rows = {(r["height"], r["channel"]): r for r in records.calibrated_settings()}
    keys = [(trace.HEIGHT, "upper"), (0.089483193, "upper"), (-0.002758772, "wide")]
    polynomials = {k: trace.placement_prefixes(nt, nr, *k) for k in keys}
    pairs = []
    for k, weight in zip(keys[:2], (0.8, 0.69), strict=True):
        coeff = 0.0
        allowance = 0.0
        reference = []
        for key, w in ((k, weight), (keys[2], 1 - weight)):
            poly, err = polynomials[key]
            row = rows[key]
            norm = poly / row["se"]
            norm[0] -= row["observed"] / row["se"]
            coeff = coeff + w * norm
            allowance += w * sum(err.values()) / row["se"]
            reference.append(
                dict(
                    height_m=key[0],
                    channel=key[1],
                    observed_rad=row["observed"],
                    statistical_se_rad=row["se"],
                    published_band_rad=row["trace"],
                )
            )
        span = trace.ball_span(coeff) + allowance
        lo, hi = min(coeff[0] - span), max(coeff[0] + span)
        pairs.append(
            dict(
                readings=reference,
                weights=[weight, 1 - weight],
                minimum_weighted_pull=lo,
                maximum_weighted_pull=hi,
                minimum_at_axis_placement=min(coeff[0]) - allowance,
                minimum_negative_return_weight=max(0.0, lo - 2) / (hi - lo),
                total_numerical_and_series_allowance=allowance,
            )
        )
    flo, fb = trace.florence_trace(a.NOMINAL, nft, disk)
    prompt_err = fb["quadrature_and_table_bound_rad"] + trace.ARITHMETIC
    published, combined_se = trace.analyse.published_transfer()
    required = (
        (trace.analyse.MEASURED - 2 * combined_se - 0.000007)
        * (flo[-1] - prompt_err)
        / (published - 0.000007)
    )
    late = memory.late_fraction_bound(fb["maximum_rad"], required)
    near, far = trace.cut_masks(nt)
    pointwise = []
    for key in keys[:2]:
        r = rows[key]
        poly, _ = polynomials[key]
        centre, gradient = centre_errors(nt, nr, 13)
        sensitivity = np.hypot(poly[1], poly[2])
        if (
            abs(poly[0, -1] - r["local"]) > 1e-6
            or abs(sensitivity[-1] - r["local_position_se"]) > 1e-6
        ):
            raise ArithmeticError(
                "Prompt phase or source-position uncertainty disagrees with archive."
            )
        early_min, late_min = min(poly[0, near]) - centre, min(
            0.0, min(poly[0, far]) - centre
        )
        early_se, late_se = (
            max(sensitivity[near]) + gradient,
            max(sensitivity[far]) + gradient,
        )
        lower = memory.lower_with_late_fraction(early_min, late_min, late)
        max_se = early_se + late * max(0.0, late_se - early_se)
        excess = lower - r["observed"] - 2 * hypot(max_se, r["se"])
        ref_z = (r["reference"] - r["observed"]) / hypot(
            r["reference_position_se"], r["se"]
        )
        pointwise.append(
            dict(
                height_m=key[0],
                channel=key[1],
                observed_rad=r["observed"],
                statistical_se_rad=r["se"],
                published_band_rad=r["trace"],
                published_pull=ref_z,
                early_min_rad=early_min,
                late_min_rad=late_min,
                early_position_se_max_rad=early_se,
                late_position_se_max_rad=late_se,
                conditional_minimum_rad=lower,
                conditional_position_se_max_rad=max_se,
                conditional_minimum_pull=memory.pointwise_lower_pull(
                    early_min, late_min, early_se, late_se, late, r["observed"], r["se"]
                ),
                excess_over_pointwise_ceiling_rad=excess,
                actual_fringe_excess_rad=excess / 13,
                uniform_centre_error_rad=centre,
                uniform_position_se_error_rad=gradient,
            )
        )
    return dict(
        resolution=resolution,
        cut_s=2 * a.NOMINAL.pulse_spacing,
        florence_late_fraction_max=late,
        stanford_pairs=pairs,
        pointwise=pointwise,
    )
