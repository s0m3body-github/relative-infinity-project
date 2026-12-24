"""Public ETH Fig. 4 rotations, relative modal phases and the matched reversal."""

import math
from statistics import mean

from simulator.comparison import Reading, Score, paired_report

from .circle import chamber_bounds, raw_reversal
from .field import MASS1, MASS2, angle
from .workbook import sheet_rows


def measurements():
    return [
        {
            "harmonic": h,
            "date": v["A"],
            "rotation": v["B"],
            "distance_mm": v["C"],
            "velocity": v["D"],
            "velocity_sd": v["E"],
            "phase": v["H"],
            "phase_sd": v["I"],
            "reference_phase": v["J"],
            "reference_phase_sd": v["K"],
        }
        for h, v in sheet_rows("Source_Data_Fig4.xlsx")
    ]


def report():
    data = measurements()
    # The workbook includes a second reduction labelled 02-Mar at 330.0 rather
    # than the surveyed 330.27 mm. It is not another independent phase reference.
    origins = {}
    for h in (2, 4):
        base = [
            r
            for r in data
            if r["rotation"] == "CW-CW"
            and r["harmonic"] == h
            and not (r["date"] == "02-Mar-22" and r["distance_mm"] == 330)
        ]
        origins[h] = mean(angle(r["distance_mm"] / 1000, h, "CW-CW") for r in base)
    targets = [r for r in data if r["rotation"] != "CW-CW"]
    obs = [
        Reading(
            f"{int(r['harmonic'])} × shaft, {r['rotation']}, {r['distance_mm']:.2f} mm, {r['date']}",
            r["phase"],
            r["phase_sd"],
        )
        for r in targets
    ]
    pred = [
        angle(r["distance_mm"] / 1000, r["harmonic"], r["rotation"])
        - origins[r["harmonic"]]
        for r in targets
    ]
    small = [
        angle(r["distance_mm"] / 1000, r["harmonic"], r["rotation"], 48, 96)
        - origins[r["harmonic"]]
        for r in targets
    ]
    ref = [r["reference_phase"] for r in targets]
    # The same generous one-percent additive complex-force allowance is applied
    # to both, alongside the published 95% model and measured statistical widths.
    force_angle = math.degrees(math.asin(0.01))
    # Referencing the phase can accumulate an additional unknown error at the reference.
    origin_sd = {
        h: max(
            r["phase_sd"]
            for r in data
            if r["rotation"] == "CW-CW" and r["harmonic"] == h
        )
        for h in (2, 4)
    }
    widths = [
        2 * force_angle
        + 1.96 * (r["reference_phase_sd"] + origin_sd[r["harmonic"]] + r["phase_sd"])
        for r in targets
    ]

    def score(p):
        ds = [abs(y - b.value) / w for y, b, w in zip(p, obs, widths)]
        return Score(
            p,
            max(ds) <= 1,
            {
                "within_allowance": sum(d <= 1 for d in ds),
                "total": len(ds),
                "max_multiple": max(ds),
                "maximum_phase_residual_deg": max(
                    abs(x - v.value) for x, v in zip(p, obs)
                ),
            },
        )

    result = paired_report(
        "rotating-bars-directional-phase",
        "https://doi.org/10.3929/ethz-b-000618524",
        "All opposite-rotation phases within the published widths plus a one-percent complex contamination at the target and the phase reference.",
        "Published 3D Newtonian volume and finite-element beam calculation",
        "degrees",
        obs,
        score(pred),
        score(ref),
        family="Newtonian gravity",
    )
    d = 296.27
    negative, positive = (
        next(
            r
            for r in targets
            if r["rotation"] == rot and r["harmonic"] == 2 and r["distance_mm"] == d
        )
        for rot in ("CCW-CW", "CW-CCW")
    )
    # Complex conjugation in the common co-rotating phase convention. Unequal
    # rotor masses cause only a small common rotation of the ideal phase origin.
    residual = -negative["phase"] - positive["phase"]
    symmetric_phase_bias = 2 * abs(origins[2])
    # If each of target, donor and common phase reference can carry independent
    # parasitic vectors of fraction e, the reversal residual can be as large as 4 asin(e).
    result["reversal"] = {
        "distance_mm": d,
        "calibration_degrees": negative["phase"],
        "observed_degrees": positive["phase"],
        "equal_bar_forecast": -negative["phase"],
        "residual_degrees": residual,
        "unequal_bar_origin_correction_degrees": -2 * origins[2],
        "required_fractional_extra_force": math.sin(
            math.radians(max(0, abs(residual) - symmetric_phase_bias) / 2)
        ),
        "required_fraction_including_reference": math.sin(
            math.radians(max(0, abs(residual) - symmetric_phase_bias) / 4)
        ),
        "reference_3d_degrees": positive["reference_phase"],
        "mass_ratio": MASS2 / MASS1,
    }
    result["origins_deg"] = origins
    result["matched_inputs"] = {
        "workbook_rows": len(data),
        "opposite_rotations": len(targets),
        "maximum_grid_change_deg": max(abs(x - y) for x, y in zip(pred, small)),
        "one_percent_angle": force_angle,
    }
    result["widths_degrees"] = widths
    result["raw_reversal"] = raw_reversal()
    result["chamber_control"] = chamber_bounds(result["raw_reversal"])
    return result
