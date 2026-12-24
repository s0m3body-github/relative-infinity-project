"""Reproduce the calibrations, adverse transfer trials and the angular exclusion."""

import argparse
from dataclasses import asdict
from functools import cache
import json
from math import exp, fsum, sqrt
from pathlib import Path

from ... import readout, records
from .. import experiment, mixture, original, redistribution
from . import certificate, compact, measurements as measured, phases, transfer


def ball_angle_bounds(energies, cells=4096):
    a, b = compact.anchors()
    bounds = {e: [float("inf"), 0.0] for e in energies}
    step = (compact.FIRST_ZERO + 1e-14) / cells
    for i in range(cells):
        middle = (i + 0.5) * step
        square = {}
        for e in energies:
            s = sqrt(e / 100)
            f = abs(compact.overlap(s * middle))
            # The normalized z marginal gives |F'| <= E|z| = 3/8.
            pad = (3 / 8) * s * step / 2 + 1e-14
            square[e] = max(f - pad, 0) ** 2, (f + pad) ** 2
        low = max(b[0] / square[54.4][1], max(a[0], 0) / square[100][1])
        high = b[2] / square[54.4][0]
        if square[100][0]:
            high = min(high, a[2] / square[100][0])
        if low <= high:
            for e in energies:
                bounds[e][0] = min(bounds[e][0], low * square[e][0])
                bounds[e][1] = max(bounds[e][1], high * square[e][1])
    return bounds


def trial_envelopes(run, modes, limits):
    out = []
    for energy, angles in (
        (54, (20, 100, 130)),
        (100, (30, 45, 60)),
        (200, (30, 45, 60)),
    ):
        for angle in angles:
            c = transfer.curve(run, energy, angle, "excitation", modes)
            low, high = c.envelope(*limits[energy])
            if energy != 54:
                elastic = readout.intensities(run, energy, angle)["elastic"]
                low, high = elastic / high, elastic / low
            out.append(
                dict(
                    energy_eV=energy,
                    angle_deg=angle,
                    observable="excitation" if energy == 54 else "ratio",
                    lower=low,
                    upper=high,
                )
            )
    return out


def summary(report, tolerance):
    rows = report["comparison"]["points"]

    def inside(p, key):
        return abs(p[key] - p["observed"]) <= tolerance * p["observed_se"]

    return dict(
        total=len(rows),
        within=sum(inside(p, "hajduch") for p in rows),
        reference_within=sum(inside(p, "standard") for p in rows),
        reference_only=[
            p["setting"]
            for p in rows
            if inside(p, "standard") and not inside(p, "hajduch")
        ],
    )


def audit(run, path):
    @cache
    def predict(e, a, _path):
        return readout.intensities(run, e, a)

    reports = [
        ("summed", records.collision("excitation", path, predict, each_angle=True), 2),
        ("ratios", records.collision("ratio", path, predict), 3),
        ("elastic", experiment.elastic_report(path, predict), 2),
        ("orbitals", measured.orbitals(predict), 2),
        ("photon", records.corrected(path, predict), 2),
        ("stokes", records.stokes(path, predict), 2),
        ("lifetime", records.lifetime(path), 2),
    ]
    result = {k: summary(r, tol) for k, r, tol in reports}
    result["mixture_within_25"] = sum(
        abs(
            mixture.signed_error(
                predict(100, row["angle_deg"], path)["excitation"], row
            )
        )
        <= 2
        for row in mixture.measurements()
    )
    reductions = list(original.reductions(path, predict))
    result["six_molecular_ratios"] = {
        name: sum(r["candidate_inside"] for r in reductions if r["calibration"] == name)
        for name in ("present", "lloyd", "external")
    }
    result["54_eV_excitation"] = {
        a: predict(54, a, path)["excitation"] for a in (20, 100, 130)
    }
    result["54.4_eV_real_correlation"] = {
        a: predict(54.4, a, path)["real"] for a in (30, 140)
    }
    result["54.4_eV_10_deg_2p"] = predict(54.4, 10, path)["two_p"]
    return result


def results():
    path = transfer.TARGET
    run = readout.archive(path)
    energies = sorted(map(float, run["partials"]))
    fit = transfer.calibrate()
    stats = {k: v for k, v in fit.items() if not isinstance(v, transfer.Curve)}
    modes = transfer.directions(run)
    mixture_rows = list(mixture.measurements())
    weights = transfer.strip_weights([r["angle_deg"] for r in mixture_rows])
    quadratics = [
        redistribution.quadratic(run, 100, r["angle_deg"]) for r in mixture_rows
    ]
    total = [fsum(w * c[i] for w, c in zip(weights, quadratics)) for i in range(3)]
    gain = redistribution.solve_scale(*total, stats["count100"][1])
    trials = {
        "prior_median_gain": audit(redistribution.fitted_model()[0], path),
        "strip_gain": audit(redistribution.redistribute(run, gain), path),
    }
    stats["strip_amplitude_gain"] = gain
    transit = {
        e: [
            f(
                transfer.angle_at(a, b, e)
                for a in fit["alpha100"][::2]
                for b in fit["alpha54"][::2]
            )
            for f in (min, max)
        ]
        for e in energies
    }
    limits = {
        "strip_constant": dict.fromkeys(energies, fit["alpha100"][::2]),
        "strip_transit": transit,
        "two_anchor_ball": ball_angle_bounds(energies),
    }
    for name, angles in (
        ("strip_constant", {e: fit["alpha100"][1] for e in energies}),
        (
            "strip_transit",
            {
                e: transfer.angle_at(fit["alpha100"][1], fit["alpha54"][1], e)
                for e in energies
            },
        ),
        ("two_anchor_ball", {e: compact.fit().angle(e) for e in energies}),
    ):
        trials[name] = dict(
            angles=angles,
            input_angle_bounds=limits[name],
            input_envelopes=trial_envelopes(run, modes, limits[name]),
            **audit(transfer.transform(run, angles), path)
        )
    for path in (transfer.TARGET, experiment.COLUMNS / "target36.json"):
        base = readout.archive(path)
        alpha = measured.calibration(path)["observed"]
        for profile, function in measured.PROFILES.items():
            trial = measured.model_run(path, profile)
            trials[path.stem + "_" + profile] = dict(
                angles={e: function(base, alpha, e) for e in energies},
                **audit(trial, path)
            )
    frost = []
    for r in records.rows(measured.HERE / "orbitals.csv"):
        if r["frost_s"]:
            a = int(r["angle_deg"])
            p = measured.predict(54.4, a, profile="orbital")
            frost.append(
                dict(
                    angle_deg=a,
                    published_sum=float(r["frost_s"]) + float(r["frost_p"]),
                    inferred_ratio=float(r["frost_s"]) / float(r["frost_p"]),
                    orbital_ratio=p["two_s"] / p["two_p"],
                    optical_ratio=float(r["cco_s"]) / float(r["cco_p"]),
                )
            )
    radius = run["settings"]["inner"]
    finite = {}
    for e in energies:
        k = compact.momentum(e)
        value, error = compact.orbital_cells(k, radius, 65536)
        finite[e] = dict(
            closed=compact.orbital_overlap(k, radius),
            shells=value,
            bound=error,
            hydrogen_reference=(1 + k * k) ** -2,
        )
    c20 = transfer.curve(run, 54, 20, "excitation", modes)
    floor = c20.inverse(0.9)
    return dict(
        strip_calibrations=stats,
        compact_ball=asdict(compact.fit()),
        median_rotation_100=measured.calibration(),
        median_inputs=compact.calibration_roots(),
        strength_for_20_degree_lower_edge={
            name: floor / function(run, 1, 54)
            for name, function in measured.PROFILES.items()
        },
        trials=trials,
        frost_ratio_control=frost,
        shell_count=65536,
        finite_orbital=finite,
        uniform_cutoff_overlap_error_bound=2
        * exp(-radius)
        * (1 + radius + radius**2 / 2),
        no_common_rotation=certificate.exclusion(),
        published_phase_trials=phases.diagnostic(),
        retrospective_complex_interpolation=phases.interpolation(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(results(), indent=2, allow_nan=False) + "\n")
