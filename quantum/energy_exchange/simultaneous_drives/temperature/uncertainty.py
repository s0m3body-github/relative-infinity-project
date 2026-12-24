"""Propagate shared thermometer references, cold calibration and zero-power fits together."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from . import records

OUT = Path(__file__).parent / "data/sensitivity.json"


def training_loss(gain, energy, temperature, thermometer, base, observed):
    predicted = (
        np.interp(np.sqrt(50**2 + gain * energy), temperature, thermometer) - base
    )
    return np.sum((predicted - observed) ** 2)


def simulate(repetitions=512):
    bath, series = records.inputs()
    rng = np.random.default_rng(41376)
    thermal = {}
    for q in (1, 2):
        b = [r for r in bath if int(r["spin"]) == q]
        temp = np.array([float(r["bath_mK"]) for r in b])
        nominal = np.array([float(r["center_MHz"]) * 1000 for r in b])
        runs = {
            t: np.array(records.curve(series, q, t)[0]) for t in (50, 100, 150, 200)
        }
        se0 = {t: records.curve(series, q, t)[1] for t in runs}
        E = runs[50][1:, 0]
        gains = np.linspace(0, (600**2 - 200**2) / max(E), 401)
        cold_T = np.sqrt(50**2 + gains[:, None] * E)
        samples = []
        for _ in range(repetitions):
            rough = {
                key: rng.normal() for key in sorted({r["rough_reference"] for r in b})
            }
            thermometer = nominal + np.array(
                [
                    1000
                    * (
                        float(r["rough_se_MHz"]) * rough[r["rough_reference"]]
                        + float(r["fringe_se_MHz"]) * rng.normal()
                    )
                    for r in b
                ]
            )
            vals = {
                t: a[1:, 1] + rng.normal(size=len(E)) * a[1:, 2] - rng.normal() * se0[t]
                for t, a in runs.items()
            }
            base = np.interp(50, temp, thermometer)
            loss = (np.interp(cold_T, temp, thermometer) - base - vals[50]) ** 2
            idx = np.argmin(loss.sum(axis=1))
            left, right = gains[max(idx - 1, 0)], gains[min(idx + 1, len(gains) - 1)]

            gain = minimize_scalar(
                training_loss,
                args=(E, temp, thermometer, base, vals[50]),
                bounds=(left, right),
                method="bounded",
            ).x
            errors = []
            controls = []
            high = []
            for t in (100, 150, 200):
                pred = np.interp(
                    np.sqrt(t**2 + gain * E), temp, thermometer
                ) - np.interp(t, temp, thermometer)
                errors.extend(pred - vals[t])
                controls.extend(vals[t])
                high.append(pred[-1])
            samples.append(
                [
                    gain,
                    records.rms(errors),
                    records.rms(controls),
                    records.rms(errors) - records.rms(controls),
                    *high,
                ]
            )
        keys = [
            "gain_mK2_per_pi",
            "rms_kHz",
            "zero_rms_kHz",
            "excess_rms_kHz",
            "high_100_kHz",
            "high_150_kHz",
            "high_200_kHz",
        ]
        thermal[q] = {
            k: v.tolist()
            for k, v in zip(keys, np.percentile(samples, [2.5, 50, 97.5], axis=0).T)
        }
    delay = [
        (
            float(r["setting"]),
            1000 * (float(r["center_MHz"]) - 15978),
            1000 * float(r["conditional_se_MHz"]),
        )
        for r in series
        if r["axis"] == "delay_us"
    ]
    data = np.array(delay)
    t, y, se = data.T
    simple = np.polyfit(t[::2], y[::2], 1)
    straight_rms = float(np.sqrt(np.mean((np.polyval(simple, t[1::2]) - y[1::2]) ** 2)))
    # Fit the three-parameter exponential with linear regression conditional on its time constant.
    time_constants = np.geomspace(10, 100000, 500)
    exp_grid = np.exp(-t[None, ::2] / time_constants[:, None])
    centered = exp_grid - exp_grid.mean(axis=1)[:, None]
    denom = (centered**2).sum(axis=1)
    samples = []
    for _ in range(repetitions):
        sampled = y + rng.normal(size=len(y)) * se
        train = sampled[::2]
        amplitude = centered @ (train - train.mean()) / denom
        base = train.mean() - amplitude * exp_grid.mean(axis=1)
        idx = np.argmin(
            ((base[:, None] + amplitude[:, None] * exp_grid - train) ** 2).sum(axis=1)
        )
        samples.append(time_constants[idx])
    return {
        "draws": repetitions,
        "seed": 41376,
        "conditional_95_percent_ranges": thermal,
        "recovery_tau_us_percentiles": np.percentile(samples, [2.5, 50, 97.5]).tolist(),
        "recovery_tau_at_upper_bound": int(
            np.sum(np.asarray(samples) == time_constants[-1])
        ),
        "linear_drift_interleaved_rms_kHz": straight_rms,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=OUT)
    out = parser.parse_args().out
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(simulate(), indent=2) + "\n")
