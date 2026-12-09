"""Replay the 30 eV Michigan angular comparison from the archived path cross sections."""

import csv
import sys
from pathlib import Path

from .grafe30 import ANGLES, readings

DATA = Path(__file__).with_name("data")


def read_paths():
    with (DATA / "grafe30-paths.csv").open(newline="", encoding="utf-8") as stream:
        return [
            {key: float(value) for key, value in row.items()}
            for row in csv.DictReader(stream)
        ]


def score(point, curve, orbitals, prediction, line_low, line_high):
    observed = point["observed"]
    difference = prediction - observed
    half_width = (
        point["upper"] - observed if difference >= 0 else observed - point["lower"]
    )
    if point["lower_inner"] <= line_low <= line_high <= point["upper_inner"]:
        figure_reading = "inside"
    elif line_high < point["lower_outer"] or line_low > point["upper_outer"]:
        figure_reading = "outside"
    else:
        figure_reading = "ambiguous"
    return {
        "angle_deg": int(point["angle_deg"]),
        "curve": curve,
        "orbitals": orbitals,
        "observed": observed,
        "plotted_lower": point["lower"],
        "plotted_upper": point["upper"],
        "predicted": prediction,
        "prediction_minus_observed": difference,
        "signed_plotted_half_widths": difference / half_width,
        "inside_plotted_bar": point["lower"] <= prediction <= point["upper"],
        "figure_reading": figure_reading,
    }


def comparison():
    points = readings()
    paths = read_paths()
    by_setting = {(row["angle_deg"], row["orbitals"]): row for row in paths}
    expected = {(angle, n) for angle in ANGLES for n in (34, 36)}
    if tuple(row["angle_deg"] for row in points) != ANGLES:
        raise ValueError("The Michigan comparison requires all thirteen measured angles.")
    if len(paths) != len(expected) or by_setting.keys() != expected:
        raise ValueError("Expected one path record per angle and orbital target.")
    for point in points:
        for orbitals in (34, 36):
            path = by_setting[point["angle_deg"], orbitals]
            fraction = path["active_fraction"]
            inactive = (1 - fraction) * path["inactive"]
            mixture = inactive + fraction * (7 * path["dipole"] + path["singlet"]) / 8
            preceding = inactive + fraction * path["preceding_active"]
            for name, value in (("7:1 mixture", mixture), ("Preceding rule", preceding)):
                yield score(point, name, orbitals, value, value, value)
        for name in ("pecs", "ccc"):
            yield score(
                point, name.upper(), "", point[name], point[name + "_low"], point[name + "_high"]
            )


if __name__ == "__main__":
    rows = list(comparison())
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
