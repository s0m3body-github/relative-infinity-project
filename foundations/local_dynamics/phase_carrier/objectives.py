"""Test a terminal energy minimum and a phase-path cost at fixed calibration."""

import argparse
from math import exp, pi, cos, sqrt
from pathlib import Path
from statistics import mean

from .study import HERE, save, table

EXCHANGE = HERE.parents[2] / "quantum/energy_exchange"


def energy(out):
    source = table(EXCHANGE / "shared_phase/results/energy_predictions.csv")
    rows = []
    for r in source:
        turns = float(r["flux_turns"])
        spectrum = [2 * cos(2 * pi * (turns + m) / 3) for m in (0, 1, -1)]
        low = min(spectrum)
        obs = float(r["observed"])
        matched = float(r["retained"])
        rows.append(
            dict(
                flux_turns=turns,
                branch=r["branch"],
                observed=obs,
                ground=low,
                prepared=matched,
                standard=float(r["standard"]),
                ground_minus_observed=low - obs,
                prepared_minus_observed=matched - obs,
                ground_minus_standard=low - float(r["standard"]),
                ground_in_stroke=float(r["stroke_low"])
                <= low
                <= float(r["stroke_high"]),
                lowest_prepared=abs(low - matched) < 1e-7,
            )
        )
    save(out / "energy_objectives.csv", rows)
    return [
        dict(
            test="terminal interaction energy",
            candidate=key,
            points=len(rows),
            rms=sqrt(mean(r[key] ** 2 for r in rows)),
            turns="",
            action_ratio="",
        )
        for key in ("ground_minus_observed", "prepared_minus_observed")
    ]


def swap(out):
    cfg = next(
        r
        for r in table(EXCHANGE / "phase_current/results/swap_scores.csv")
        if r["split"] == "time_forward" and r["k"] == "0"
    )
    rows = [
        r
        for r in table(EXCHANGE / "cavity_memory/results/circuit_predictions.csv")
        if r["split"] == "time_forward"
    ]

    def readout(t, travel, end):
        angle = float(cfg["phase_rad"]) + 2 * pi * travel * t / end
        return (
            float(cfg["offset"])
            + float(cfg["drift_per_us"]) * t / 1000
            + exp(-t / 1500) * float(cfg["amplitude"]) * cos(angle)
        )

    horizons = []
    for idx, last in enumerate(rows[1:], 1):
        horizon = int(last["ns"])
        advance = float(cfg["fit_MHz"]) * horizon / 1000
        for name, turns in (
            ("shortest arc", advance - round(advance)),
            ("calibrated winding", advance),
        ):
            residuals = [
                readout(int(r["ns"]), turns, horizon) - float(r["observed"])
                for r in rows[:idx]
            ]
            horizons.append(
                dict(
                    horizon_ns=horizon,
                    candidate=name,
                    interior_readings=idx,
                    rms=sqrt(mean(v * v for v in residuals)),
                )
            )
    save(out / "horizon_sensitivity.csv", horizons)
    end = max(int(r["ns"]) for r in rows)
    winding = float(cfg["fit_MHz"]) * end / 1000
    shortest = winding - round(winding)
    result, scores = [], []
    for candidate, travel in (
        ("shortest arc", shortest),
        ("calibrated winding", winding),
    ):
        errors = []
        for r in rows:
            t = int(r["ns"])
            pred = readout(t, travel, end)
            obs, standard = float(r["observed"]), float(r["standard"])
            errors.append(pred - obs)
            result.append(
                dict(
                    ns=t,
                    candidate=candidate,
                    observed=obs,
                    sem=r["block_sem"],
                    predicted=pred,
                    standard=standard,
                    minus_observed=pred - obs,
                    standard_minus_observed=standard - obs,
                    minus_standard=pred - standard,
                )
            )
        scores.append(
            dict(
                test="least squared phase change",
                candidate=candidate,
                points=len(rows),
                rms=sqrt(mean(x * x for x in errors)),
                turns=travel,
                action_ratio=(travel / winding) ** 2,
            )
        )
    save(out / "swap_objectives.csv", result)
    return scores


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/phase-carrier"))
    out = p.parse_args().out
    out.mkdir(exist_ok=True, parents=True)
    save(out / "objective_scores.csv", energy(out) + swap(out))
