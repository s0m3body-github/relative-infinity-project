"""Published signed frequency changes on two spins and a separate cooling experiment."""

import csv
from math import hypot
from pathlib import Path
from statistics import mean

from simulator.evidence import Reading, Score, paired_report, rms

from . import model

HERE = Path(__file__).parent
SOURCE = "Undseth et al., Phys. Rev. X 13 041015 (2023), Figures 2, 5 and 6; Zenodo 8233351, v2."


def inputs(directory=HERE / "data"):
    with (directory / "bath.csv").open() as f:
        bath = list(csv.DictReader(f))
    with (directory / "centers.csv").open() as f:
        series = list(csv.DictReader(f))
    return bath, series


def thermometer(rows, q):
    data = [
        (float(r["bath_mK"]), 1000 * float(r["center_MHz"]))
        for r in rows
        if int(r["spin"]) == q
    ]
    return tuple(zip(*data))


def curve(rows, q, bath):
    lines = [
        r
        for r in rows
        if int(r["spin"]) == q and int(r["bath_mK"]) == bath and r["axis"] == "pulse_mV"
    ]
    zero = lines[0]
    assert float(zero["setting"]) == 0.0
    return [
        (
            model.energy(float(r["setting"])),
            1000 * (float(r["center_MHz"]) - float(zero["center_MHz"])),
            1000 * float(r["conditional_se_MHz"]),
        )
        for r in lines
    ], 1000 * float(zero["conditional_se_MHz"])


def thermal(directory=HERE / "data"):
    baths, series = inputs(directory)
    readings = []
    predicted = []
    stats = {}
    spin_criteria = []
    for q in (1, 2):
        therm = thermometer(baths, q)
        training, _ = curve(series, q, 50)
        gains = {p: model.gain_for(therm, training, p) for p in (2, 4)}
        all_errors = []
        zero_errors = []
        calibrated = {e: model.connected_heating(therm, y) for e, y, _ in training}
        for temp in (20, 50, 100, 150, 200):
            arr, se0 = curve(series, q, temp)
            sub = []
            observed = []
            errors = []
            alt = []
            per_amplitude = []
            for e, y, se in arr[1:]:
                v = model.shift(therm, temp, e, gains[2])
                sub.append(v - y)
                observed.append(y)
                errors.append(se)
                alt.append(model.shift(therm, temp, e, gains[4], 4) - y)
                heat = calibrated[e][0] ** 2 - 50**2
                per_amplitude.append(model.shift(therm, temp, 1, heat) - y)
                if temp >= 100:
                    readings.append(
                        Reading(
                            f"Q{q} {temp} mK {e:.6f} equivalent pi pulses",
                            y,
                            hypot(se, se0),
                        )
                    )
                    predicted.append(v)
            w = [1 / s**2 for s in errors]
            chi = sum(a * b * b for a, b in zip(w, sub)) - sum(
                a * b for a, b in zip(w, sub)
            ) ** 2 / (1 / se0**2 + sum(w))
            stats[f"Q{q}-{temp}"] = {
                "rms_kHz": rms(sub),
                "quartic_rms_kHz": rms(alt),
                "cold_per_amplitude_rms_kHz": rms(per_amplitude),
                "cold_clipped_bins": sum(clipped for _, clipped in calibrated.values()),
                "cold_per_amplitude_high_kHz": observed[-1] + per_amplitude[-1],
                "zero_rms_kHz": rms(observed),
                "quadratic_gain_mK2_per_pi": gains[2],
                "quartic_gain_mK4_per_pi": gains[4],
                "shared_zero_se_kHz": se0,
                "largest_observed_kHz": observed[-1],
                "largest_predicted_kHz": observed[-1] + sub[-1],
                "conditional_chi_square": chi,
                "count": len(sub),
            }
            if temp >= 100:
                all_errors.extend(sub)
                zero_errors.extend(observed)
        spin_criteria.append(rms(all_errors) < rms(zero_errors))
    score = Score(
        predicted,
        all(spin_criteria),
        {
            "rms_kHz": rms(v - r.value for r, v in zip(readings, predicted)),
            "zero_rms_kHz": rms(r.value for r in readings),
            "spins_beating_zero": sum(spin_criteria),
        },
    )
    out = paired_report(
        "spin-thermal-transfer",
        SOURCE,
        "Beat a zero shift on each spin across the withheld 100, 150 and 200 mK scans.",
        "Ordinary equilibrium thermometer with C proportional to T and the same microwave calibration",
        "kHz",
        readings,
        score,
        score,
        family="Spin thermometry",
    )
    out["spin_beats_zero"] = spin_criteria
    out["by_spin_and_temperature"] = stats
    return out


def recovery(directory=HERE / "data"):
    _, series = inputs(directory)
    data = [
        (
            float(r["setting"]),
            1000 * (float(r["center_MHz"]) - 15978.0),
            1000 * float(r["conditional_se_MHz"]),
        )
        for r in series
        if r["axis"] == "delay_us"
    ]
    train, held = data[::2], data[1::2]
    fit = model.recovery_fit(train)
    pred = [model.recovery_value(fit, t) for t, _, _ in held]
    readings = [Reading(f"{t:g} us", v, se) for t, v, se in held]
    zero = mean(y for _, y, _ in train)
    err = rms(v - row[1] for v, row in zip(pred, held))
    flat = rms(zero - y for _, y, _ in held)
    score = Score(pred, err < flat, {"rms_kHz": err, "constant_rms_kHz": flat})
    out = paired_report(
        "spin-pulse-recovery",
        SOURCE,
        "Predict the odd-indexed delay settings more accurately than a constant calibrated on the same even settings.",
        "Ordinary one-mode exponential thermal relaxation",
        "kHz relative to 15.978 GHz",
        readings,
        score,
        score,
        family="Spin thermometry",
    )
    short, late = data[:11], data[11:]
    shortfit = model.recovery_fit(short)
    out.update(
        equilibrium_kHz=fit[0],
        amplitude_kHz=fit[1],
        tau_us=fit[2],
        early_only_fit=shortfit,
        time_extrapolation_rms_kHz=rms(
            model.recovery_value(shortfit, t) - y for t, y, _ in late
        ),
        time_extrapolation_constant_rms_kHz=rms(
            mean(v for _, v, _ in short) - y for _, y, _ in late
        ),
    )
    return out


if __name__ == "__main__":
    import json

    print(json.dumps([thermal(), recovery()], indent=2))
