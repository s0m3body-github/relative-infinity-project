"""Switched caesium phases, reversed nuclear redshift and optical exchange spectra."""

import cmath
import csv
import re
from fractions import Fraction as F
from math import acos, atan2, cos, hypot, pi, sqrt
from pathlib import Path

from gravity.static_fields.compare_static_gravity import root_bounds
from quantum.electron_current.hajduch_electron_current import conj, mul
from simulator.evidence import Reading, Score, paired_report, rms, rows
from simulator.local import rotation

from .cadence import ATOMIC_MASS_SI, LIGHT_SI, PLANCK_SI

DATA = Path(__file__).parent / "data"
SOURCE_FIELD = 35.2
FIELD_SE = 1.0


def summaries(data):
    weights = [1 / s**2 for _, s in data]
    sw = sum(weights)
    center = sum(w * x for w, (x, s) in zip(weights, data, strict=True)) / sw
    chi = sum(w * (x - center) ** 2 for w, (x, s) in zip(weights, data, strict=True))
    return {
        "n": len(data),
        "weighted_mean": center,
        "internal_error": 1 / sqrt(sw),
        "reduced_chi2": chi / (len(data) - 1),
        "scaled_error": sqrt(chi / (len(data) - 1) / sw),
    }


def represented_drop(drop, tolerance):
    """Enclose 1-sqrt(k/K) for a requested small lapse drop by counting ports."""
    if not 0 < drop < F(1, 2) or not 0 < tolerance < drop:
        raise ValueError("Require a resolved positive lapse drop below one half")
    blocked_fraction = 2 * drop - drop**2
    capacity = 1
    while F(1, capacity) > tolerance:
        capacity *= 2
    busy = round(capacity * blocked_fraction)
    ratio = F(busy, capacity)
    lo, hi = root_bounds(1 - ratio, capacity * 2)
    enclosure = [ratio / (1 + s) for s in (hi, lo)]
    assert max(abs(p - drop) for p in enclosure) <= tolerance
    return capacity, busy, enclosure


def held_clock(separation_um, field_nm_s2=F("35.2")):
    """Convert the independently specified field to a stationary matter phase gradient."""
    length = F(separation_um) * F(1, 10**6)
    scale = F(LIGHT_SI**2 * 10**9) / length
    capacity, busy, enclosure = represented_drop(
        field_nm_s2 / scale, F(1, 10**10) / scale
    )
    cycles = F("132.90545196") * ATOMIC_MASS_SI * LIGHT_SI**2 * F("2.3") / PLANCK_SI
    if cycles * enclosure[1] >= F(1, 2):
        raise ValueError("The chosen hold requires phase unwrapping")
    drop = sum(enclosure) / 2
    upper = rotation(-cycles, 65)
    lower = rotation(-cycles * (1 - drop), 65)
    real, imag = mul(conj(upper), lower)
    phase = atan2(float(imag), float(real))
    acceleration = phase * float(scale / cycles) / (2 * pi)
    assert abs(acceleration - float(field_nm_s2)) < 1e-10
    return {
        "ports": capacity,
        "busy": busy,
        "hold_phase_rad": phase,
        "acceleration_nm_s2": acceleration,
    }


def held_atom():
    data = [
        (float(r["Mean Value (nm/s^2)"]), float(r["Std (nm/s^2)"]))
        for r in rows(DATA / "panda_blocks.csv")
    ]
    blocks = summaries(data)
    blocks["distinct_rows"] = len(set(data))
    with (DATA / "panda_separations.csv").open() as f:
        groups = []
        for separation, record in csv.reader(f):
            match = re.fullmatch(r"Around\[([\d.]+), ([\d.]+)\]", record)
            obs, se = map(float, match.groups())
            calc = held_clock(separation)
            pred = calc["acceleration_nm_s2"]
            groups.append(
                {
                    "separation_um": float(separation),
                    "observed_nm_s2": obs,
                    "stat_se": se,
                    "hajduch": pred,
                    "standard": SOURCE_FIELD,
                    "predicted_minus_observed": pred - obs,
                    "ports": calc["ports"],
                    "busy": calc["busy"],
                    "hold_phase_rad": calc["hold_phase_rad"],
                }
            )
    weights = [1 / g["stat_se"] ** 2 for g in groups]
    pred = sum(w * g["hajduch"] for w, g in zip(weights, groups, strict=True)) / sum(
        weights
    )
    observed = 33.3
    obs_se = hypot(5.6, 2.7)
    combined = hypot(obs_se, FIELD_SE)

    def score(p):
        return Score(
            [p],
            abs(p - observed) <= 1.96 * combined,
            {"signed_standard_errors": (p - observed) / combined},
        )

    out = paired_report(
        "held-caesium-source-phase",
        "Panda et al. (2024), Eq. 2 and final switched acceleration",
        "Within 1.96 combined measurement and independent source-field standard errors.",
        "Newtonian source gravity and atom-interferometer phase",
        "nm/s², towards the tungsten source",
        [Reading("mass-in/out and above/below double difference", observed, obs_se)],
        score(pred),
        score(SOURCE_FIELD),
        family="Gravitational matter-wave phase",
    )
    # Fieller interval for the response multiplying the independently estimated field.
    z2 = 1.96**2
    a = SOURCE_FIELD**2 - z2 * FIELD_SE**2
    b = observed * SOURCE_FIELD
    rad = sqrt(b * b - a * (observed**2 - z2 * obs_se**2))
    out.update(
        blocks=blocks,
        histogram_total=sum(
            int(r["Number"]) for r in rows(DATA / "panda_histogram.csv")
        ),
        block_halves=[
            summaries(data[: len(data) // 2]),
            summaries(data[len(data) // 2 :]),
        ],
        separation_groups=groups,
        source_field_se=FIELD_SE,
        stat=5.6,
        syst=2.7,
        gain=observed / SOURCE_FIELD,
        gain_interval=[(b - rad) / a, (b + rad) / a],
        printed_budget_quadrature=hypot(
            *(float(r["uncertainty_nm_s2"]) for r in rows(DATA / "panda_budget.csv"))
        ),
    )
    return out


def pound_snider():
    raw = rows(DATA / "pound_snider.csv")
    observed, se = float(raw[-1]["gain"]), float(raw[-1]["stat_se"])
    systematic_limit = sum(
        float(r["absolute_limit_on_gain"]) for r in rows(DATA / "pound_budget.csv")
    )
    heights = []
    predictions = []
    for r in raw[2:4]:
        double_shift = F(r["expected_double_shift_e_minus15"]) * F(1, 10**15)
        capacity, busy, drops = represented_drop(
            double_shift / 2, double_shift * F(1, 10**14)
        )
        # Two directions, frequency ratios 1/N and N. Taking the difference
        # avoids any common line offset and gives the positive reported sign.
        gains = [d * (1 + 1 / (1 - d)) / double_shift for d in drops]
        predictions.append(float(sum(gains) / 2))
        heights.append(
            {
                "record": r["record"],
                "nominal_double_shift": float(double_shift),
                "gain": float(r["gain"]),
                "stat_se": float(r["stat_se"]),
                "ports": capacity,
                "busy": busy,
                "gain_enclosure": list(map(str, gains)),
            }
        )
    baseline = summaries([(r["gain"], r["stat_se"]) for r in heights])
    prediction = summaries(
        list(zip(predictions, [r["stat_se"] for r in heights], strict=True))
    )["weighted_mean"]

    def score(p):
        minimum = max(0, abs(p - observed) - systematic_limit) / se
        return Score(
            [p],
            minimum <= 1.96,
            {"minimum_stat_errors": minimum, "signed_stat_errors": (p - observed) / se},
        )

    out = paired_report(
        "pound-snider-stationary-shift",
        "Pound and Snider (1965), pp. B799–B802",
        "Within 1.96 counting standard errors after allowing the full published systematic limit.",
        "Weak stationary gravitational redshift",
        "ratio to doubled gh/c²",
        [Reading("full and short reversed paths, corrected", observed, se)],
        score(prediction),
        score(1.0),
        family="Stationary gravitational redshift",
    )
    out.update(
        heights=heights,
        height_combination=baseline,
        systematic_limit=systematic_limit,
        nonlinearity_correction=0.002,
    )
    from foundations.local_dynamics.contact_clock.measurements import tower as contact_tower
    out["contact_exchange"] = contact_tower(out["comparison"]["points"][0], systematic_limit)
    return out


def endpoint_transfer():
    """Use the Fe clock to express the Cs result in clock-defined potential units."""
    atom = held_atom()
    (cs,) = atom["comparison"]["points"]
    tower = pound_snider()
    (fe,) = tower["comparison"]["points"]
    controls = []

    def compare(endpoints, gain):
        prediction = endpoints * SOURCE_FIELD * gain
        # Independent field and tower estimates. Retain the variance of their product.
        error = hypot(
            cs["observed_se"],
            endpoints * gain * FIELD_SE,
            endpoints * SOURCE_FIELD * fe["observed_se"],
            endpoints * FIELD_SE * fe["observed_se"],
        )
        return prediction, (prediction - cs["observed"]) / error

    for endpoints in (0, 1, 2):
        gain = fe["observed"]
        prediction, pull = compare(endpoints, gain)
        if endpoints:
            target = cs["observed"] / (endpoints * SOURCE_FIELD)
            gain = max(
                gain - tower["systematic_limit"],
                min(gain + tower["systematic_limit"], target),
            )
        controls.append(
            {
                "variable_endpoints": endpoints,
                "prediction_nm_s2": prediction,
                "predicted_minus_observed_nm_s2": prediction - cs["observed"],
                "pull": pull,
                "most_favourable_pull": compare(endpoints, gain)[1],
            }
        )
    return controls


def optical_step(state, q, phase):
    a, b = state
    return (
        cmath.exp(1j * (q / 2 + phase)) * (a + 1j * b) / sqrt(2),
        cmath.exp(-1j * q / 2) * (b + 1j * a) / sqrt(2),
    )


def folded_band(q, phase):
    first = optical_step(optical_step((1, 0), q, phase), q, -phase)
    second = optical_step(optical_step((0, 1), q, phase), q, -phase)
    trace = (first[0] + second[1]) / 2
    assert abs(trace.imag) < 1e-12
    return acos(max(-1, min(1, trace.real))) / pi


def fiber_bands():
    raw = rows(DATA / "fiber_bands.csv")
    observed = []
    standard = []
    local = []
    blind = []
    frame = []
    for r in raw:
        q = float(r["momentum_pi"]) * pi
        phi = float(r["phase_pi"]) * pi
        observed.append(
            Reading(
                f"φ/π={r['phase_pi']}, Q/π={r['momentum_pi']}", abs(float(r["peak_pi"]))
            )
        )
        local.append(folded_band(q, phi))
        standard.append(acos((cos(q) - cos(phi)) / 2) / pi)
        blind.append(folded_band(q, 0))
        frame.append(abs(float(r["frame_peak_pi"])))

    def errors(pred, obs):
        return [
            rms([p - o for p, o in zip(pred[i : i + 8], obs[i : i + 8], strict=True)])
            for i in (0, 8)
        ]

    values = [r.value for r in observed]
    control = errors(blind, values)

    def score(pred):
        er = errors(pred, values)
        return Score(
            pred,
            max(er) <= 0.08 and all(e < b for e, b in zip(er, control, strict=True)),
            {"rms_phase_0_5_pi": er[0], "rms_phase_0_8_pi": er[1]},
        )

    out = paired_report(
        "fiber-exchange-bands",
        "Lechevalier et al. (2021), experimental Fig. 3a,b",
        "Each RMS at most 0.08π and smaller than with modulation off.",
        "Published two-loop Floquet dispersion",
        "absolute quasienergy / π",
        observed,
        score(local),
        score(standard),
        family="Coherent optical exchanges",
    )
    out.update(
        phase_blind_rms=control,
        outer_axes_rms=errors(local, frame),
        signed_peaks_pi=[float(r["peak_pi"]) for r in raw],
        display_half_widths_pi=[float(r["half_display_width_pi"]) for r in raw],
    )
    return out
