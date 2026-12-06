"""Use the separately measured 1999 excitation to test one common finite outgoing-channel transfer."""

import argparse
from copy import deepcopy
from fractions import Fraction
from functools import cache
import json
from math import sqrt
from pathlib import Path
from statistics import median

from .. import records, readout
from . import experiment, mixture, original as molecular, reproduce


def quadratic(run, energy, angle):
    """Excited intensity A + 2t B + t² C, t equal to the amplitude multiplier minus one."""
    full = readout.amplitudes(run, energy, angle)
    finite = readout.amplitudes(run, energy, angle, topup=False)
    a = b = c = 0.0
    for (speed, waves), (_, partials), multiplicity in zip(
        full[1:], finite[1:], (1, 1, 2), strict=True
    ):
        for weight, wave, part in zip(
            readout.SPIN_WEIGHTS, waves, partials, strict=True
        ):
            w = speed * weight * multiplicity
            a += w * abs(wave) ** 2
            b += w * (wave.conjugate() * part).real
            c += w * abs(part) ** 2
    return a, b, c


def solve_scale(a, b, c, measurement):
    """Positive-slope solution continuously connected to unit gain at the nominal intensity."""
    discriminant = b * b + c * (measurement - a)
    if b <= 0 or discriminant < 0:
        raise ValueError(
            "The measurement cannot be inverted on the nominal monotone branch"
        )
    return 1 + (measurement - a) / (b + sqrt(discriminant))


def calibration_points(path):
    run = readout.archive(path)
    for row in mixture.measurements():
        q = quadratic(run, 100, row["angle_deg"])
        yield dict(
            angle_deg=row["angle_deg"],
            **{k: solve_scale(*q, row[k]) for k in ("observed", "lower", "upper")}
        )


def calibration(path):
    rows = list(calibration_points(path))
    return tuple(median(r[k] for r in rows) for k in ("observed", "lower", "upper"))


def capacity(run, *, upper=False):
    """Bound the limiting intensity capacity with either sign of the numerical flux allowance."""

    def norm(pair, incident=0):
        return (incident + Fraction(pair[0])) ** 2 + Fraction(pair[1]) ** 2

    capacities = []
    for e, blocks in run["partials"].items():
        for j, row in blocks.items():
            ground, *excited = row["columns"]
            if ground[0] != 0 or any(v[0] not in (1, 2) for v in excited):
                raise ValueError(
                    "The stored orbital labels do not match the detected channels"
                )
            for spin in (0, 1):
                elastic = norm(ground[2 + spin], 1)
                excitation = sum(norm(v[2 + spin]) for v in excited)
                if excitation:
                    allowance = Fraction(row["flux_error"]) + Fraction(1, 10**14)
                    available = 1 - elastic + (allowance if upper else -allowance)
                    capacities.append((available / excitation, float(e), int(j), spin))
    return min(capacities)


def redistribute(run, multiplier):
    if multiplier < 0 or Fraction(multiplier) ** 2 > capacity(run)[0]:
        raise ValueError("The proposed excitation exceeds the available outgoing flux")
    result = deepcopy(run)
    result["excited_amplitude_multiplier"] = multiplier
    for blocks in result["partials"].values():
        for row in blocks.values():
            for column in row["columns"]:
                if column[0] in (1, 2):
                    for spin in (2, 3):
                        column[spin] = [multiplier * x for x in column[spin]]
    return result


@cache
def fitted_model():
    original = experiment.COLUMNS / "target34.json"
    run = readout.archive(original)
    gain, low, high = calibration(original)
    cap, e, j, spin = capacity(run)
    output = redistribute(run, gain)
    result = dict(
        primary_target="10s9p8d7f",
        calibration_points=list(calibration_points(original)),
        amplitude_multiplier=gain,
        intensity_multiplier=gain**2,
        one_plotted_bar_intensity_envelope=[low**2, high**2],
        minimum_intensity_capacity=float(cap),
        limiting_sector=[e, j, spin],
    )
    ratios = []
    for entry in reproduce.observations():
        energy, angle = int(entry["energy_eV"]), int(entry["angle_deg"])
        obs, err = float(entry["observed"]), float(entry["quoted"])
        q = quadratic(run, energy, angle)
        a, b, c = q
        # Intersect the input envelope with available flux before propagating it.
        l, h = low - 1, min(high, sqrt(float(cap))) - 1
        if h < l:
            raise ValueError(
                "The external calibration envelope exceeds the flux budget"
            )
        ts = [l, h]
        if c and l < -b / c < h:
            ts.append(-b / c)
        elastic = records.prediction(energy, angle, original)["elastic"]
        allowed = [
            solve_scale(a, b, c, elastic / boundary) ** 2
            for boundary in (obs + 3 * err, obs - 3 * err)
        ]
        extreme = [elastic / (a + 2 * t * b + t * t * c) for t in ts]
        value = readout.intensities(output, energy, angle)["ratio"]
        reference = float(entry["cco"])
        ratios.append(
            dict(
                energy_eV=energy,
                angle_deg=angle,
                observed=obs,
                quoted=err,
                candidate=value,
                reference=reference,
                signed_candidate_errors=(value - obs) / err,
                signed_reference_errors=(reference - obs) / err,
                accepted_intensity_lower=allowed[0],
                accepted_intensity_upper=allowed[1],
                calibration_ratio_lower=min(extreme),
                calibration_ratio_upper=max(extreme),
                inside_for_entire_calibration_envelope=min(extreme) >= obs - 3 * err
                and max(extreme) <= obs + 3 * err,
            )
        )
    result["ratios"] = ratios
    result["intensity_interval_for_six_ratios_and_available_flux"] = [
        max(r["accepted_intensity_lower"] for r in ratios),
        min(float(cap), *(r["accepted_intensity_upper"] for r in ratios)),
    ]
    return output, result


def training_record():
    return dict(
        source=mixture.SOURCE,
        method="Median of the 25 positive-slope finite-amplitude multipliers at 100 eV; same multiplier at each energy.",
        optical_density_setting=[200, 25],
        observations=[
            [z[k] for k in ("angle_deg", "observed", "lower", "upper")]
            for z in mixture.measurements()
        ],
    )


def predictor(energy, angle, _path):
    output, _ = fitted_model()
    return readout.intensities(output, energy, angle)


def report():
    path = experiment.COLUMNS / "target34.json"
    _, summary = fitted_model()
    r = records.collision("ratio", path, predictor)
    r["case"] = "hydrogen-mixture-calibrated-ratio"
    r["source"] += ", " + mixture.SOURCE
    r["excitation_calibration"] = training_record()
    r["intensity_multiplier"] = summary["intensity_multiplier"]
    r["one_plotted_bar_intensity_envelope"] = list(
        summary["one_plotted_bar_intensity_envelope"]
    )
    r["minimum_intensity_capacity"] = summary["minimum_intensity_capacity"]
    r["intensity_interval_for_six_ratios_and_available_flux"] = list(
        summary["intensity_interval_for_six_ratios_and_available_flux"]
    )
    r["calibration_envelope"] = deepcopy(summary["ratios"])
    r["molecular_reductions"] = list(molecular.reductions(path, predictor))
    return r


def excitation_report():
    path = experiment.COLUMNS / "target34.json"
    run = readout.archive(path)
    r = records.collision("excitation", path, predictor, each_angle=True)
    r["case"] = "hydrogen-calibrated-excitation-angle"
    r["source"] += ", " + mixture.SOURCE
    r["excitation_calibration"] = training_record()
    requirements = []
    caps = {}
    for p in r["comparison"]["points"]:
        obs, se = p["observed"], p["observed_se"]
        if abs(p["standard"] - obs) > 2 * se or abs(p["hajduch"] - obs) <= 2 * se:
            continue
        energy, angle = (int(s.split()[0]) for s in p["setting"].split(", "))
        a, b, c = quadratic(run, energy, angle)
        if energy not in caps:
            e = str(float(energy))
            caps[energy] = float(
                capacity({"partials": {e: run["partials"][e]}}, upper=True)[0]
            )
        cap = caps[energy]
        t = sqrt(cap) - 1
        requirements.append(
            dict(
                energy_eV=energy,
                angle_deg=angle,
                observed=obs,
                quoted=se,
                candidate=p["hajduch"],
                reference=p["standard"],
                minimum_intensity=solve_scale(a, b, c, obs - 2 * se) ** 2,
                maximum_intensity=solve_scale(a, b, c, obs + 2 * se) ** 2,
                energy_capacity_upper=cap,
                greatest_excitation_at_this_energy=max(
                    a - 2 * b + c, a + 2 * t * b + t * t * c
                ),
            )
        )
    r["scale_requirements"] = requirements
    return r


def results(folder, destination):
    from synthesis.counterexamples.components import decisions

    output, summary = fitted_model()
    result = dict(summary)
    folder.mkdir(exist_ok=True, parents=True)
    path = folder / "externally-calibrated-34.json"
    path.write_text(json.dumps(output, separators=(",", ":"), allow_nan=False) + "\n")
    result["controls"] = {}
    result["pointwise_excitation_counterexamples"] = excitation_report()[
        "scale_requirements"
    ]
    for report in (
        records.collision("ratio", path),
        experiment.elastic_report(path),
        records.collision("excitation", path),
        records.stokes(path),
        records.corrected(path),
        records.lifetime(path),
    ):
        result["controls"][report["case"]] = dict(
            status=report["status"],
            reference_status=report["standard"]["status"],
            candidate_within=report["metrics"]["within"],
            reference_within=report["standard"]["metrics"]["within"],
            readings=report["comparison"]["points"],
            reference_only_components=[
                label for label, h, s in (decisions(report) or []) if s and not h
            ],
        )
    destination.write_text(
        json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    results(args.folder, args.output)
