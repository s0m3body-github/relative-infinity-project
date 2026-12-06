"""Reproduce the six ratios, separate cross sections and detector/target diagnostics."""

import argparse
import csv
import json
from functools import cache
from pathlib import Path

from .. import acceptance, readout, records
from ...radiation import impact
from . import benchmark, experiment, mixture, original

TARGETS = (
    ("8s7p5d4f", records.NOMINAL),
    (experiment.F_TARGET, experiment.COLUMNS / "target34.json"),
    (experiment.D_TARGET, experiment.COLUMNS / "target36.json"),
)
SIDES = experiment.COLUMNS / "sidebands.json"


def save(path, values):
    rows = iter(values)
    first = next(rows)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=first, lineterminator="\n")
        writer.writeheader()
        writer.writerow(first)
        writer.writerows(rows)


def merge(parts, output):
    runs = [readout.archive(path) for path in parts]
    run = dict(runs[0], settings=dict(runs[0]["settings"]), partials={})
    for other in runs:
        if other["target"] != run["target"] or any(
            other["settings"][k] != v
            for k, v in run["settings"].items()
            if k != "energies"
        ):
            raise ValueError("The target or numerical controls differ between the runs")
        if run["partials"].keys() & other["partials"].keys():
            raise ValueError("Duplicate collision energy")
        run["partials"].update(other["partials"])
    run["settings"]["energies"] = sorted(float(e) for e in run["partials"])
    output.write_text(json.dumps(run, separators=(",", ":"), allow_nan=False) + "\n")


def observations():
    return records.rows(impact.HERE / "data/impact_ratios.csv")


def targets():
    for name, path in TARGETS:
        for row in observations():
            energy, angle = int(row["energy_eV"]), int(row["angle_deg"])
            obs, se, ref = (float(row[k]) for k in ("observed", "quoted", "cco"))
            p = records.prediction(energy, angle, path)
            reduced = readout.intensities(
                readout.archive(path), energy, angle, lmax=96
            )["ratio"]
            upper, lower = obs + 3 * se, obs - 3 * se
            edge_distance = min(
                experiment.amplitude_distance(p["ratio"], edge)
                for edge in (upper, lower)
            )
            yield dict(
                target=name,
                energy_eV=energy,
                angle_deg=angle,
                observed=obs,
                quoted=se,
                elastic=p["elastic"],
                two_s=p["two_s"],
                two_p=p["two_p"],
                excitation=p["excitation"],
                ratio=p["ratio"],
                reference=ref,
                ratio_at_J96=reduced,
                J112_minus_J96=p["ratio"] - reduced,
                signed_candidate_errors=(p["ratio"] - obs) / se,
                signed_reference_errors=(ref - obs) / se,
                inside_three_errors=lower <= p["ratio"] <= upper,
                fractional_amplitude_to_nearest_edge=edge_distance,
                fractional_amplitude_to_central_value=experiment.amplitude_distance(
                    p["ratio"], obs
                ),
            )


def controls():
    for name, path in TARGETS:
        reports = [
            experiment.elastic_report(path),
            records.collision("excitation", path),
            records.lifetime(path),
            records.stokes(path),
            records.corrected(path),
        ]
        for report in reports:
            for p in report["comparison"]["points"]:
                se = p["observed_se"]
                yield dict(
                    target=name,
                    case=report["case"],
                    setting=p["setting"],
                    observed=p["observed"],
                    quoted=se,
                    candidate=p["hajduch"],
                    reference=p["standard"],
                    signed_candidate_errors=p["hajduch_minus_observed"] / se,
                    signed_reference_errors=p["standard_minus_observed"] / se,
                    candidate_case=report["status"],
                    reference_case=report["standard"]["status"],
                )


def beam(offset=1, side_columns=SIDES):
    for row in observations():
        energy, angle = int(row["energy_eV"]), int(row["angle_deg"])
        obs, se = float(row["observed"]), float(row["quoted"])

        @cache
        def rates(e, theta):
            p = readout.intensities(
                readout.archive(records.NOMINAL if e == energy else side_columns),
                e,
                theta,
            )
            return p["elastic"], p["excitation"]

        def summed(theta):
            a, b, c = (rates(energy + d, theta) for d in (-offset, 0, offset))
            return tuple(
                (lo + 2 * mid + hi) / 4 for lo, mid, hi in zip(a, b, c, strict=True)
            )

        for width in (0, 1, 2, 5):
            for preparation, fn in (
                ("one energy", lambda theta: rates(energy, theta)),
                ("three lines 1:2:1", summed),
            ):
                coarse = acceptance.cone_ratio(fn, angle, width, 48)
                fine = acceptance.cone_ratio(fn, angle, width, 96)
                yield dict(
                    energy_eV=energy,
                    angle_deg=angle,
                    cone_half_width_deg=width,
                    preparation=preparation,
                    observed=obs,
                    quoted=se,
                    ratio=fine,
                    signed_quoted_errors=(fine - obs) / se,
                    fine_minus_coarse=fine - coarse,
                )


def mixed_beam():
    for r in mixture.measurements():
        for name, path in TARGETS:
            p = records.prediction(100, r["angle_deg"], path)["excitation"]
            ref = r["cco"]
            yield dict(
                target=name,
                **r,
                candidate=p,
                signed_candidate_errors=mixture.signed_error(p, r),
                signed_reference_errors=(
                    None if ref is None else mixture.signed_error(ref, r)
                ),
                candidate_inside_for_all_pixel_choices=r["tight_low"]
                <= p
                <= r["tight_high"],
                reference_inside_for_all_pixel_choices=(
                    None if ref is None else r["tight_low"] <= ref <= r["tight_high"]
                )
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "product",
        choices=(
            "merge",
            "beam",
            "gun",
            "targets",
            "controls",
            "hybrids",
            "mixture",
            "reductions",
            "overlap",
        ),
    )
    parser.add_argument("output", type=Path)
    parser.add_argument("parts", nargs="*", type=Path)
    args = parser.parse_args()
    args.output.parent.mkdir(exist_ok=True, parents=True)
    if args.product == "merge":
        merge(args.parts, args.output)
    elif args.product == "hybrids":
        save(
            args.output,
            (
                v
                for name, path in TARGETS
                for v in benchmark.comparisons(readout.archive(path), name)
            ),
        )
    elif args.product == "reductions":
        save(
            args.output,
            (
                dict(target=name, **r)
                for name, path in TARGETS
                for r in original.reductions(path)
            ),
        )
    elif args.product == "gun":
        save(args.output, beam(0.3, experiment.COLUMNS / "gun-lines.json"))
    else:
        save(
            args.output,
            {
                "beam": beam,
                "targets": targets,
                "controls": controls,
                "mixture": mixed_beam,
                "overlap": mixture.older_overlap,
            }[args.product](),
        )
