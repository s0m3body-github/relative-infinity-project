"""Score reversal and conditional transfer separately on six complete held-out drives."""

from dataclasses import asdict, replace
from statistics import mean

from simulator.evidence import Reading, Score, paired_report, rms

from . import phase


def report():
    tracks = phase.read_scans()
    calibrations, splits = {}, {}
    observations, candidates, references, sweeps, sensitivity = [], [], [], [], []
    for q, scans in tracks.items():
        train, held = splits[q] = phase.partition(scans)
        fit = calibrations[q] = phase.calibrate(train)
        primary = phase.forecasts(q, held, fit)
        standard = phase.forecasts(q, held, fit, local=False)
        for h, s in zip(primary, standard, strict=True):
            label = f"{q} A={h['amplitude']:.6f}, ±{h['detuning_MHz']} MHz"
            observations.append(Reading(label, h["observed_odd"]))
            candidates.append(h)
            references.append(s)
        for a in held:
            group = [r for r in primary if r["amplitude"] == a]
            sweeps.append(
                {
                    "spin": q,
                    "amplitude": a,
                    "raw_phase_count": len(held[a]),
                    "observed_odd_mean_rad": mean(r["observed_odd"] for r in group),
                    "predicted_odd_mean_rad": mean(r["odd"] for r in group),
                    "observed_even_mean_rad": mean(r["observed_even"] for r in group),
                    "predicted_even_mean_rad": mean(r["even"] for r in group),
                    "odd_error_rms_rad": rms(
                        r["odd"] - r["observed_odd"] for r in group
                    ),
                    "even_error_rms_rad": rms(
                        r["even"] - r["observed_even"] for r in group
                    ),
                    "no_reversal_odd_rms_rad": rms(r["observed_odd"] for r in group),
                }
            )
        for delta in (-0.001, 0.001):
            alt = phase.calibrate(train, fit.center + delta)
            rows = phase.forecasts(q, held, alt)
            sensitivity.append(
                {
                    "spin": q,
                    "center_shift_MHz": 1000 * delta,
                    "odd_error_rms_rad": rms(
                        r["odd"] - r["observed_odd"] for r in rows
                    ),
                    "even_error_rms_rad": rms(
                        r["even"] - r["observed_even"] for r in rows
                    ),
                    "even_per_odd_at_100MHz": 0.1 * alt.even_slope / alt.gain,
                }
            )

    def score(rows):
        passed = True
        for group in sweeps:
            sub = [
                v
                for v in rows
                if (v["spin"], v["amplitude"]) == (group["spin"], group["amplitude"])
            ]
            obs = [v["observed_odd"] for v in sub]
            passed &= (
                mean(obs) > 0
                and mean(v["odd"] for v in sub) > 0
                and rms(v["odd"] - v["observed_odd"] for v in sub) < rms(obs)
            )
        return Score(
            [v["odd"] for v in rows],
            bool(passed),
            {
                "odd_rms_rad": rms(v["odd"] - v["observed_odd"] for v in rows),
                "no_reversal_rms_rad": rms(v["observed_odd"] for v in rows),
                "even_rms_rad": rms(v["even"] - v["observed_even"] for v in rows),
            },
        )

    result = paired_report(
        "spin-detuning-reversal",
        "https://doi.org/10.1038/s41567-026-03466-2",
        "Each held-out sweep must have a positive mean odd phase and its dispersive prediction must improve "
        "on zero odd phase in RMS over the seven detunings. No individual phase errors are published.",
        "Ac Stark phase proportional to power divided by signed detuning",
        "rad, half-difference",
        observations,
        score(candidates),
        score(references),
        family="Dispersive spin control",
    )
    for p, h, s in zip(
        result["comparison"]["points"], candidates, references, strict=True
    ):
        p.update(
            observed_even_rad=h["observed_even"],
            hajduch_even_rad=h["even"],
            standard_even_rad=s["even"],
            hajduch_even_minus_observed=h["even"] - h["observed_even"],
            standard_even_minus_observed=s["even"] - h["observed_even"],
            hajduch_even_minus_standard=h["even"] - s["even"],
        )
    result.update(
        calibration={q: asdict(f) for q, f in calibrations.items()},
        sweeps=sweeps,
        resonance_sensitivity=sensitivity,
        published_phase_counts={
            q: sum(map(len, sc.values())) for q, sc in tracks.items()
        },
    )
    # Conditional cross-spin hypothesis: equal even phase per unit of local Stark response at |Δ|=100 MHz.
    # Q4's first sweep fixes its intercept under each hypothesis. Q4's odd response calibrates delivery.
    src, target = calibrations["Q3"], calibrations["Q4"]
    control, held = splits["Q4"]
    a0 = min(control)

    def transferred(slope):
        trial = replace(target, even_slope=slope, offset=0)
        low = phase.forecasts("Q4", {a0: control[a0]}, trial)
        anchored = replace(
            trial, offset=mean(r["observed_even"] - r["even"] for r in low)
        )
        return phase.forecasts("Q4", held, anchored)

    variants = {
        "Q3_power_scaled": src.even_slope * target.gain / src.gain,
        "Q4_local": target.even_slope,
        "constant": 0.0,
    }
    transfer = {}
    for name, slope in variants.items():
        rows = transferred(slope)
        transfer[name] = {
            "slope_rad_per_amplitude_squared": slope,
            "rms_rad": rms(r["even"] - r["observed_even"] for r in rows),
            "heldout_sweeps": [
                {
                    "amplitude": a,
                    "predicted_rad": mean(
                        r["even"] for r in rows if r["amplitude"] == a
                    ),
                    "observed_rad": mean(
                        r["observed_even"] for r in rows if r["amplitude"] == a
                    ),
                    "predicted_minus_observed_rad": mean(
                        r["even"] - r["observed_even"]
                        for r in rows
                        if r["amplitude"] == a
                    ),
                }
                for a in held
            ],
        }
    result["Q3_to_Q4_even_phase"] = transfer
    return result
