"""Run a finite exchange and two published-measurement examples."""

import argparse
import json
from fractions import Fraction as Q
from math import sqrt
from pathlib import Path
from statistics import mean, stdev

from . import protocols, standard
from .comparison import Reading, Score, paired_report, rows

HERE = Path(__file__).resolve().parent
STUDIES = HERE.parent / "quantum/energy_exchange"
CAVITY_SOURCE = "https://doi.org/10.1038/s41467-024-50201-7"


def raised_clock():
    # Chou et al., Fig. 3. Inputs are shared nominal geometry, independent of the clock reading.
    radius, height, g, c = Q(6371000), Q("0.33"), Q("9.80"), 299792458
    mass_length = g * radius**2 / c**2
    measurement, sigma = 4.1, 1.6  # fractional shift in units of 1e-17

    def score(shift):
        pred = float(shift(radius, height, mass_length) * 10**17)
        residual = (pred - measurement) / sigma
        return Score(
            [pred],
            abs(residual) <= 2,
            {
                "predicted_shift_1e17": pred,
                "observed_shift_1e17": measurement,
                "quoted_uncertainty_1e17": sigma,
                "residual_in_quoted_sigma": residual,
            },
        )

    return paired_report(
        "raised-clock",
        "https://doi.org/10.1126/science.1192720",
        "Net fractional frequency increase lies within two quoted statistical uncertainties.",
        "GR (stationary Schwarzschild clocks)",
        "fractional shift / 1e-17",
        [Reading("33 cm lift", measurement, sigma)],
        score(protocols.raised_clock_shift),
        score(standard.raised_clock_shift),
        family="GR",
    )


def photon_yield(trial=False):
    (ref,) = (
        r
        for r in rows(STUDIES / "detuning/results/chevron_transfer.csv")
        if Q(r["nominal_detuning_MHz"]) == 0
    )
    blocks = rows(HERE / "tomography_blocks.csv")
    data = {
        m: [
            (float(r["one_photon"]), float(r["two_photon"]))
            for r in blocks
            if r["method"] == m
        ]
        for m in ("Wigner", "characteristic")
    }
    if [len(v) for v in data.values()] != [8, 10]:
        raise ValueError("Incomplete tomography block inputs")
    char = data["characteristic"]
    rate, rate_se = Q(ref["fit_rate_MHz"]), Q(ref["block_SE_MHz"])
    observed = [(m, mean(b for _, b in entries)) for m, entries in data.items()]

    def efficiency(f, calibrators):
        # Common apparatus calibration; never fit to either two-photon target.
        if not trial:
            return Q(1)
        eta = mean(a for a, _ in calibrators) / (
            1 - standard.swap_population(30 * f / 1000)
        )
        if not 0 <= eta <= 1:
            raise ValueError("The calibration lies outside the stage-survival model")
        return Q(str(eta))

    def jackknife_se(deleted):
        return (len(deleted) - 1) * stdev(deleted) / sqrt(len(deleted))

    def score(target_probability):
        def forecast(f, calibrators):
            return target_probability(
                30 * f / 1000, 20 * f / 1000, efficiency(f, calibrators)
            )

        target = forecast(rate, char)
        rate_error = (
            abs(forecast(rate + rate_se, char) - forecast(rate - rate_se, char)) / 2
        )
        metrics = {
            "predicted_target": target,
            "stage_survival": float(efficiency(rate, char)),
            "rate_only_standard_error": rate_error,
        }
        keep = [char[:i] + char[i + 1 :] for i in range(len(char))]
        dropped = [forecast(rate, k) for k in keep]
        passed = True
        for method, y in observed:
            if method == "characteristic":
                block_se = jackknife_se(
                    [
                        p - mean(b for _, b in k)
                        for p, k in zip(dropped, keep, strict=True)
                    ]
                )
            else:
                w = data[method]
                obs_se = stdev(b for _, b in w) / sqrt(len(w))
                block_se = sqrt(jackknife_se(dropped) ** 2 + obs_se**2)
            residual = target - y
            passed = passed and abs(residual) <= 3 * (block_se + rate_error)
            metrics.update(
                {
                    f"{method}_observed": y,
                    f"{method}_residual": residual,
                    f"{method}_residual_block_se": block_se,
                }
            )
        return Score([target] * len(observed), passed, metrics)

    return paired_report(
        "two-photon-yield",
        CAVITY_SOURCE,
        "Both target overlaps lie within three (block SE + rate SE) of the pulse prediction; diagnostic only.",
        "Resonant Jaynes–Cummings ladder",
        "target probability",
        [
            Reading(m, y, stdev(b for _, b in data[m]) / sqrt(len(data[m])))
            for m, y in observed
        ],
        score(protocols.two_photon_target),
        score(standard.two_photon_target),
        family="Circuit QED",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["exchange", "raised-clock", "two-photon-yield"])
    parser.add_argument("--preparation", choices=["ideal", "stage-survival"], default="ideal")
    args = parser.parse_args()
    if args.case == "exchange":
        at_a = protocols.swap_population(Q(1, 4))
        print(f"P(A) = {float(at_a):.9f}   P(B) = {float(1 - at_a):.9f}")
        return 0
    if args.case == "raised-clock":
        report = raised_clock()
    else:
        report = photon_yield(trial=args.preparation == "stage-survival")
    print(json.dumps(report, indent=2, allow_nan=False))
    return int(report["status"] != "PASS")


if __name__ == "__main__":
    raise SystemExit(main())
