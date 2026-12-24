"""Voltage forecasts and displacement-free tests on the two membrane devices."""

import argparse
from collections import defaultdict
from itertools import permutations, product
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from foundations.local_dynamics.phase_carrier.study import save, table

from ..measured_response import analyse as archive

HERE = Path(__file__).resolve().parent


def deflection(v, offset, gamma):
    """Stable root of u(1-u)^2 = gamma (V-offset)^2, u=x/d < 1/3."""
    w = gamma * (np.asarray(v) - offset) ** 2
    stable = w < 4 / 27
    theta = np.arccos(np.clip(27 * w / 2 - 1, -1, 1)) / 3
    return np.where(stable, (2 + 2 * np.cos(theta + 2 * np.pi / 3)) / 3, np.nan)


def mech(v, offset, gamma, baseline, reference):
    u = deflection(v, offset, gamma)
    return (reference + baseline) * np.sqrt(
        np.maximum(0, 1 - 2 * u / (1 - u))
    ) - reference


def fit_static(v, m, reference):
    def gamma(p):
        return (4 / 27) * p[1] / max(abs(v - p[0])) ** 2

    def residual(p):
        return mech(v, p[0], gamma(p), p[2], reference) - m

    fit = least_squares(
        residual,
        [0, 0.3, 0],
        bounds=([-35, 1e-10, -120], [35, 0.999999, 120]),
        xtol=1e-13,
        gtol=1e-10,
        ftol=1e-13,
    )
    assert fit.success
    return fit.x[0], gamma(fit.x), fit.x[2]


def cavity(t, part, base, linear):
    # t=x/(d-x). The small-displacement slope at x=0 is common to both readouts.
    if linear:
        return base - (5050 + base) * part / 2 * t / (1 + t)
    return (5050 + base) / np.sqrt(1 + part * t) - 5050


def cold(out):
    values = defaultdict(list)
    raw = archive.read("membrane.csv")
    for r in raw:
        values[r["channel"], int(r["bias_V"])].append(float(r["shift"]))
    vm = np.array(sorted(v for k, v in values if k == "mechanical_Hz"))
    vc = np.array(sorted(v for k, v in values if k == "cavity_MHz"))
    m = np.array([np.mean(values["mechanical_Hz", i]) for i in vm])
    c = np.array([np.mean(values["cavity_MHz", i]) for i in vc])
    records = []
    parameters = []

    def record(split, channel, model, v, observed, pred):
        for voltage, y, h in zip(v, observed, pred, strict=True):
            records.append(
                {
                    "split": split,
                    "channel": channel,
                    "model": model,
                    "bias_V": voltage,
                    "observed": y,
                    "predicted": h,
                    "minus_observed": h - y,
                }
            )

    for split, select in (
        ("inner", lambda x: abs(x) <= 10),
        ("negative", lambda x: x <= 0),
        ("positive", lambda x: x >= 0),
    ):
        train = select(vm)
        offset, gamma, bm = fit_static(vm[train], m[train], 1660)
        calc = mech(vm, offset, gamma, bm, 1660)
        record(
            split, "mechanical_Hz", "voltage plate", vm[~train], m[~train], calc[~train]
        )
        for channel, v, y in (("mechanical_Hz", vm, m), ("cavity_MHz", vc, c)):
            mask = select(v)
            for model, design in (
                ("voltage quadratic", np.array([v**0, v, v**2]).T),
                ("voltage squared", np.array([v**0, v**2]).T),
            ):
                coeff = np.linalg.lstsq(design[mask], y[mask], rcond=None)[0]
                record(split, channel, model, v[~mask], y[~mask], design[~mask] @ coeff)
        for label in ("voltage", "measured mechanics"):
            if label == "voltage":
                v, y = vc, c
                u = deflection(v, offset, gamma)
                ratio = u / (1 - u)
            else:
                v, y = vm, c[np.searchsorted(vc, vm)]
                ratio = (1 - ((1660 + m) / (1660 + bm)) ** 2) / 2
            sel = select(v)
            for linear in (False, True):
                name = label + (" linear RF" if linear else " plate RF")
                p = least_squares(
                    lambda p, t, target, approximation: (
                        cavity(t, *p, approximation) - target
                    ),
                    [0.2, 0],
                    args=(ratio[sel], y[sel], linear),
                    bounds=([0, -100], [1, 100]),
                    xtol=1e-13,
                    ftol=1e-13,
                )
                assert p.success
                pred = cavity(ratio, *p.x, linear)
                record(split, "cavity_MHz", name, v[~sel], y[~sel], pred[~sel])
                parameters.append(
                    {
                        "split": split,
                        "model": name,
                        "offset_V": offset,
                        "gamma_per_V2": gamma,
                        "mech_baseline_Hz": bm,
                        "participation": p.x[0],
                        "RF_baseline_MHz": p.x[1],
                    }
                )
    save(out / "cold_predictions.csv", records)
    save(out / "cold_parameters.csv", parameters)
    scores = []
    for split, channel, model in dict.fromkeys(
        (r["split"], r["channel"], r["model"]) for r in records
    ):
        e = np.array(
            [
                r["minus_observed"]
                for r in records
                if (r["split"], r["channel"], r["model"]) == (split, channel, model)
            ]
        )
        scores.append(
            {
                "split": split,
                "channel": channel,
                "model": model,
                "n": len(e),
                "rms": archive.rms(e),
                "mean": np.mean(e),
            }
        )
    save(out / "cold_scores.csv", scores)
    contrasts = []
    for a in (10, 15, 20):
        for channel, transform in (
            ("mechanical_Hz", lambda s: (1660 + s) ** 2),
            ("cavity_MHz", lambda s: (5050 + s) ** -2),
        ):
            triplet = [values[channel, i] for i in (-a, 0, a)]

            def ratio(v, transform=transform):
                n, z, p = map(transform, v)
                return (p - z) / (n - z)

            spread = [ratio(t) for t in product(*triplet)]
            contrasts.append(
                {
                    "abs_bias_V": a,
                    "channel": channel,
                    "ratio": ratio(list(map(np.mean, triplet))),
                    "min_pass": min(spread),
                    "max_pass": max(spread),
                }
            )
    save(out / "cold_contrasts.csv", contrasts)

    # Exploratory test of a common monotone transfer. Require the two complete
    # repeat intervals to be disjoint in opposite directions.
    reversals = []
    for a, b in permutations(vm, 2):
        dm = min(values["mechanical_Hz", a]) - max(values["mechanical_Hz", b])
        dc = min(values["cavity_MHz", b]) - max(values["cavity_MHz", a])
        if dm > 0 and dc > 0:
            reversals.append(
                {
                    "higher_mechanical_bias_V": a,
                    "lower_mechanical_bias_V": b,
                    "mechanical_separation_Hz": dm,
                    "opposing_cavity_separation_MHz": dc,
                    "survives_one_marker_radius": (dm > 2 * 2.44 and dc > 2 * 0.71),
                }
            )
    save(out / "cold_order_reversals.csv", reversals)


def response(f, f0, width):
    return 1 / (4 * np.pi**2 * np.hypot(f0**2 - f**2, width * f))


def warm(out):
    stat = table(HERE / "data/warm_static.csv")
    v, m = np.array([[float(r["bias_V"]), float(r["shift_Hz"])] for r in stat]).T
    sweeps = defaultdict(list)
    for r in table(HERE / "data/warm_driven.csv"):
        sweeps[float(r["drive_V"])].append(
            [float(r["frequency_Hz"]), float(r["amplitude_nm"])]
        )

    def shape(rows):
        f, y = np.array(rows).T
        peak = max(y)

        def res(p):
            h = response(f, p[0], p[1])
            return p[2] * h / max(h) - y / peak

        fit = least_squares(
            res, [f[np.argmax(y)], 7, 1], bounds=([1935, 0.1, 0.1], [1970, 70, 3])
        )
        assert fit.success
        f0, width, height = fit.x
        return f0, width, height * peak / max(response(f, f0, width)) * 1e-9

    f0, width, acc0 = shape(sweeps[0.25])
    shapes = []
    for drive, rows in sweeps.items():
        fr, fw, acc = shape(rows)
        shapes.append(
            {
                "drive_V": drive,
                "frequency_Hz": fr,
                "width_Hz": fw,
                "acceleration_per_V": acc / drive,
                "peak_nm": max(y for _, y in rows),
            }
        )
    save(out / "warm_shape.csv", shapes)
    preds = []
    static = []
    params = []
    for ref in (1950, 2040):
        for maximum in (25, 30):
            mask = v <= maximum
            off, g, b = fit_static(v[mask], m[mask], ref)
            u = deflection(4, off, g)
            gain = (
                2
                * 708e-9
                * (2 * np.pi * (ref + b)) ** 2
                * g
                * abs(4 - off)
                / (1 - u) ** 2
            )
            for vi, yi, hi in zip(v, m, mech(v, off, g, b, ref), strict=True):
                static.append(
                    {
                        "reference_Hz": ref,
                        "fit_through_V": maximum,
                        "bias_V": vi,
                        "used": vi <= maximum,
                        "observed": yi,
                        "predicted": hi,
                        "minus_observed": hi - yi,
                    }
                )
            params.append(
                {
                    "reference_Hz": ref,
                    "fit_through_V": maximum,
                    "offset_V": off,
                    "gamma": g,
                    "baseline_Hz": b,
                    "gap_nm": 708,
                    "predicted_acceleration_per_V": gain,
                    "first_sweep_acceleration_per_V": acc0 / 0.25,
                    "first_sweep_width_Hz": width,
                    "first_sweep_frequency_Hz": f0,
                }
            )
            if ref == 1950 and maximum == 25:
                for model, k in (
                    ("static force", gain),
                    ("voltage x sqrt2", gain * np.sqrt(2)),
                    ("voltage / sqrt2", gain / np.sqrt(2)),
                    ("first sweep gain", acc0 / 0.25),
                ):
                    for drive, trace in sweeps.items():
                        f, y = np.array(trace).T
                        h = 1e9 * k * drive * response(f, f0, width)
                        for fi, yi, hi in zip(f, y, h, strict=True):
                            preds.append(
                                {
                                    "model": model,
                                    "drive_V": drive,
                                    "frequency_Hz": fi,
                                    "observed_nm": yi,
                                    "predicted_nm": hi,
                                    "minus_observed": hi - yi,
                                }
                            )
    save(out / "warm_static_predictions.csv", static)
    save(out / "warm_parameters.csv", params)
    save(out / "warm_predictions.csv", preds)
    scores = []
    for model in dict.fromkeys(r["model"] for r in preds):
        for low, high in ((0.25, 0.25), (0.5, 2), (2.25, 3.75), (4, 5)):
            r = [
                p for p in preds if p["model"] == model and low <= p["drive_V"] <= high
            ]
            err = np.array([p["minus_observed"] for p in r])
            scores.append(
                {
                    "model": model,
                    "min_V": low,
                    "max_V": high,
                    "n": len(r),
                    "rms_nm": archive.rms(err),
                    "mean_nm": np.mean(err),
                }
            )
    save(out / "warm_scores.csv", scores)


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    cold(out)
    warm(out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/supported-capacitor"))
    run(p.parse_args().out)
