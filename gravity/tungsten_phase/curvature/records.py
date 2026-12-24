"""Published three-cloud phase, with the nominal reconstruction and apparatus checks."""

import csv
from dataclasses import replace
from fractions import Fraction

from gravity.tungsten_phase.analyse import truncation_bound

from simulator.evidence import Reading, Score, paired_report

from . import gravity, source


def report():
    field, pulses = gravity.published_inputs()
    with (gravity.DATA / "reported.csv").open(newline="") as stream:
        rows = {r["observable"]: r for r in csv.DictReader(stream)}
    phase = rows["upper_gradient_phase_minus_lower"]
    measured, error = float(phase["value"]), float(phase["quoted_error"])
    h1, h2, offset, slope = source.fit_layers(source.training_fields(field))
    heights = (h1, h2)
    finite = source.source_adjacent(heights, pulses, "potential", panels=48)
    reference = source.source_adjacent(heights, pulses, "force", panels=6)
    truncation = sum(truncation_bound(48, 48))
    if truncation >= Fraction(20, 10**6):
        raise ArithmeticError(
            "Nominal action quadrature exceeds the 20 microradian allowance"
        )
    scale = gravity.K * pulses.period**2 * pulses.spacing * 1e-6

    def score(pair):
        prediction = pair[1] - pair[0]
        z = (prediction - measured) / error
        return Score([prediction], abs(z) <= 2, {"residual_in_statistical_errors": z})

    result = paired_report(
        "three-cloud-gravity-phase",
        "https://doi.org/10.1103/PhysRevLett.114.013001",
        "Reconstruct the double phase within two quoted statistical errors using source heights "
        "calibrated outside the three cloud bands. This criterion tests the nominal apparatus.",
        "Newtonian extended sources and recoil-averaged three-pulse force response",
        "rad",
        [
            Reading(
                "upper pair minus lower pair, effective momentum reversed",
                measured,
                error,
            )
        ],
        score(finite),
        score(reference),
        family="Atom optics + Newtonian gravity",
    )
    train_n, train_rms, held_n, held_rms = source.field_errors(
        field, (h1, h2, offset, slope)
    )
    result["field_calibration"] = {
        "layer_heights_m": heights,
        "downward_background_micro_m_s2_at_half_metre": offset,
        "background_gradient_micro_per_s2": slope,
        "lower_apex_m": pulses.lower_apex,
        "calibration_points": train_n,
        "calibration_field_rms_micro_m_s2": train_rms,
        "withheld_cloud_region_points": held_n,
        "withheld_field_rms_micro_m_s2": held_rms,
        "action_truncation_bound_rad": float(truncation),
    }
    chart_h = gravity.adjacent_phases(field, pulses, gravity.potential_phase)
    chart_s = gravity.adjacent_phases(field, pulses, gravity.force_phase)
    derived = []
    for i, key in enumerate(("lower_gradient", "upper_gradient")):
        row = rows[key]
        obs = float(row["value"])
        h, s = finite[i] / scale + slope, reference[i] / scale + slope
        derived.append(
            {
                "setting": key,
                "unit": row["unit"],
                "observed": obs,
                "observed_se": float(row["quoted_error"]),
                "hajduch": h,
                "standard": s,
                "hajduch_minus_observed": h - obs,
                "standard_minus_observed": s - obs,
                "hajduch_minus_standard": h - s,
                "field_curve_prediction": chart_h[i] / scale,
            }
        )
    result["related_gradients_same_clouds"] = derived
    lower = rows["lower_gradient"]
    result["lower_to_upper_gradient"] = source.transfer_gradient(
        heights, pulses, slope, float(lower["value"]), float(lower["quoted_error"])
    )
    result["alternative_reductions"] = {
        "traced_field_action_rad": chart_h[1] - chart_h[0],
        "traced_field_force_rad": chart_s[1] - chart_s[0],
        "published_full_apparatus_rad": float(
            rows["collaboration_simulation"]["value"]
        ),
    }
    variations = [
        ("common apex -2.5 mm", replace(pulses, lower_apex=pulses.lower_apex - 0.0025)),
        ("common apex +2.5 mm", replace(pulses, lower_apex=pulses.lower_apex + 0.0025)),
        ("spacing -0.2 mm", replace(pulses, spacing=pulses.spacing - 0.0002)),
        ("spacing +0.2 mm", replace(pulses, spacing=pulses.spacing + 0.0002)),
        ("apex at middle pulse", replace(pulses, apex_after_middle=0)),
    ]
    result["apparatus_sensitivity"] = []
    for label, setting in variations:
        a, b = source.source_adjacent(heights, setting, "potential", panels=6)
        c, d = gravity.adjacent_phases(field, setting, gravity.potential_phase)
        result["apparatus_sensitivity"].append(
            {
                "setting": label,
                "source_phase_rad": b - a,
                "traced_field_phase_rad": d - c,
            }
        )
    return result
