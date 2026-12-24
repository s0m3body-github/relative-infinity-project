"""Held-out shape and phase comparisons using published resonant and Ramsey records."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import isotonic_regression, least_squares, minimize_scalar

HERE = Path(__file__).resolve().parent


def table(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def rms(d):
    return np.sqrt(np.mean(d**2))


def inversion(phase, k):
    """Invert the accumulated cost on each ideal resonant orbit."""
    if k == 0:
        return np.cos(phase)
    h = k / (4 + 2 * k)
    theta = phase.copy()
    for _ in range(8):
        theta -= (theta - h * np.sin(2 * theta) - phase) / (
            1 - 2 * h * np.cos(2 * theta)
        )
    if np.max(np.abs(theta - h * np.sin(2 * theta) - phase)) > 2e-12:
        raise ArithmeticError("Phase inversion residual exceeded tolerance")
    return np.cos(theta)


def swap_signal(t, params, k):
    base, drift, amplitude, f, phase = params
    angle = 2 * np.pi * f * t / 1000 + phase
    return base + drift * t / 1000 + amplitude * np.exp(-t / 1500) * inversion(angle, k)


def fit_swap(t, y, k):
    # A coarse linear scan resolves the frequency aliases before the nonlinear fit.
    envelope = np.exp(-t / 1500)
    best = np.inf
    for f in np.arange(5, 25.01, 0.2):
        angle = 2 * np.pi * f * t / 1000
        a = np.c_[
            np.ones_like(t),
            t / 1000,
            envelope * np.cos(angle),
            envelope * np.sin(angle),
        ]
        coeff = np.linalg.lstsq(a, y, rcond=None)[0]
        err = rms(a @ coeff - y)
        if err < best:
            best = err
            seed = [
                *coeff[:2],
                np.hypot(*coeff[2:]),
                f,
                np.arctan2(-coeff[3], coeff[2]),
            ]
    fit = least_squares(
        lambda p: swap_signal(t, p, k) - y,
        seed,
        bounds=(
            [-np.inf, -np.inf, 0, 5, -np.inf],
            [np.inf, np.inf, np.inf, 25, np.inf],
        ),
        ftol=1e-13,
        xtol=1e-13,
        gtol=1e-13,
    )
    assert fit.success
    return fit.x


def swap(out):
    raw = np.loadtxt(
        HERE.parent / "detuning/data/swap_counts.csv", delimiter=",", skiprows=1
    )
    raw = raw[np.isclose(raw[:, 0], 0.47)]
    t = raw[:, 1]
    blocks = raw[:, 2:] / 200.0
    assert len(t) == 50 and blocks.shape == (50, 10)
    cal = blocks[:, :5].mean(1)
    measured = blocks[:, 5:].mean(1)
    scores, records, differences, profiles = [], [], [], []
    for split, train in [
        ("interleaved", np.arange(len(t)) % 2 == 0),
        ("time_forward", t < 200),
    ]:
        test = ~train
        y = measured[test]
        increasing = isotonic_regression(y).x
        decreasing = isotonic_regression(y, increasing=False).x
        floor = min(rms(increasing - y), rms(decreasing - y))
        forecasts = []
        for k in [0, 1]:
            params = fit_swap(t[train], cal[train], k)
            pred = swap_signal(t, params, k)
            forecasts.append(pred)
            scores.append(
                {
                    "split": split,
                    "k": k,
                    "train_n": sum(train),
                    "test_n": sum(test),
                    "fit_MHz": params[3],
                    "offset": params[0],
                    "drift_per_us": params[1],
                    "amplitude": params[2],
                    "phase_rad": params[4],
                    "train_rms": rms(pred[train] - cal[train]),
                    "test_rms": rms(pred[test] - y),
                    "monotone_oracle_rms": floor,
                }
            )
        # Exploratory profile. Select the shape using calibration rows only.
        candidates = []
        for k in np.linspace(0, 1, 21):
            par = fit_swap(t[train], cal[train], k)
            pred = swap_signal(t, par, k)
            candidates.append(
                {
                    "split": split,
                    "k": k,
                    "train_rms": rms(pred[train] - cal[train]),
                    "test_rms": rms(pred[test] - y),
                }
            )
        selected = min(candidates, key=lambda row: row["train_rms"])["k"]
        for row in candidates:
            row["chosen_on_training"] = int(row["k"] == selected)
        profiles.extend(candidates)
        for i in range(len(t)):
            records.append(
                {
                    "split": split,
                    "ns": t[i],
                    "partition": "calibration" if train[i] else "test",
                    "first_1000": cal[i],
                    "last_1000": measured[i],
                    "uniform": forecasts[0][i],
                    "sharing_cost": forecasts[1][i],
                }
            )
        for i in range(5, 10):
            yb = blocks[test, i]
            differences.append(
                {
                    "split": split,
                    "acquisition_block": i + 1,
                    "cost_minus_uniform_mse": np.mean(
                        (forecasts[1][test] - yb) ** 2 - (forecasts[0][test] - yb) ** 2
                    ),
                }
            )
    table(out / "swap_scores.csv", scores)
    table(out / "swap_waveforms.csv", records)
    table(out / "paired_blocks.csv", differences)
    table(out / "shape_profile.csv", profiles)


def ramsey_fit(t, y, f):
    def matrix(delay, decay):
        angle = 2 * np.pi * f * delay / 1000
        env = np.exp(-delay * decay)
        return np.c_[np.ones_like(delay), env * np.cos(angle), env * np.sin(angle)]

    def residual(decay):
        a = matrix(t, decay)
        return rms(y - a @ np.linalg.lstsq(a, y, rcond=None)[0])

    res = minimize_scalar(
        residual, bounds=(0, 1 / 8), method="bounded", options={"xatol": 1e-11}
    )
    decay = min([0, res.x, 1 / 8], key=residual)
    coeff = np.linalg.lstsq(matrix(t, decay), y, rcond=None)[0]
    return lambda delay: matrix(delay, decay) @ coeff, decay


def ramsey(out):
    circles = np.loadtxt(
        HERE / "data/ramsey_frequencies.csv", skiprows=1, delimiter=","
    )
    x, y = circles.T
    offset = y[0] - x[0]
    freqrows = [
        {
            "detuning_MHz": d,
            "observed_MHz": o,
            "unit_slope_MHz": d,
            "first_point_offset_prediction_MHz": d + offset,
        }
        for d, o in circles
    ]
    table(out / "frequency_test.csv", freqrows)
    d = np.loadtxt(HERE / "data/ramsey_curves.csv", skiprows=1, delimiter=",")
    rows, records = [], []
    for label in np.unique(d[:, 0]):
        t, y = d[d[:, 0] == label, 1:].T
        train = t <= 60
        test = ~train
        baseline = y[train].mean()
        fixed, decay = ramsey_fit(t[train], y[train], label)
        shifted, decay2 = ramsey_fit(t[train], y[train], label + offset)
        pred, diag = fixed(t), shifted(t)
        rows.append(
            {
                "detuning_MHz": label,
                "n_test": sum(test),
                "erased_test_rms": rms(y[test] - baseline),
                "phase_test_rms": rms(y[test] - pred[test]),
                "shifted_phase_test_rms": rms(y[test] - diag[test]),
                "phase_decay_per_ns": decay,
                "shifted_decay_per_ns": decay2,
            }
        )
        for i in range(len(t)):
            records.append(
                {
                    "detuning_MHz": label,
                    "delay_ns": t[i],
                    "displaced_readout": y[i],
                    "partition": "calibration" if train[i] else "test",
                    "erased": baseline,
                    "phase": pred[i],
                    "shifted_phase": diag[i],
                }
            )
    table(out / "ramsey_scores.csv", rows)
    table(out / "ramsey_predictions.csv", records)


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    swap(out)
    ramsey(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=HERE / "results")
    run(parser.parse_args().out)
