"""Transfer each target from all six count ratios to the corrected 140-degree photon correlation."""

import argparse
from pathlib import Path
from .. import digitize, records
from . import experiment, reproduce


def upper_edge(angle, pixels):
    """Bounds for the upper two-bar edge when the marker and two caps can each move."""
    if pixels < 0:
        raise ValueError("Pixel uncertainty must be nonnegative")
    _, _, (center, top, bottom, _) = next(
        row for row in digitize.ERRATUM if row[0] == angle
    )
    edge = (783.6 - center + bottom - top) / 966.7
    change = 3 * pixels / 966.7
    return edge - change, edge + change


def transfer():
    models = [
        (18, experiment.COLUMNS / "wide18.json"),
        (24, records.NOMINAL),
        (34, experiment.COLUMNS / "target34.json"),
        (36, experiment.COLUMNS / "target36.json"),
    ]
    lower, upper = upper_edge(140, pixels=2)
    for orbitals, path in models:
        ratios = records.collision("ratio", path)
        p = next(
            p
            for p in records.corrected(path)["comparison"]["points"]
            if p["setting"] == "140 deg, real"
        )
        yield dict(
            orbitals=orbitals,
            ratios_inside=ratios["metrics"]["within"],
            ratio_45=records.prediction(100, 45, path)["ratio"],
            ratio_60=records.prediction(100, 60, path)["ratio"],
            observed_real=p["observed"],
            plotted_error=p["observed_se"],
            predicted_real=p["hajduch"],
            pecs_real=p["standard"],
            candidate_signed_errors=p["hajduch_minus_observed"] / p["observed_se"],
            reference_signed_errors=p["standard_minus_observed"] / p["observed_se"],
            smallest_graphical_upper_edge=lower,
            greatest_graphical_upper_edge=upper,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    reproduce.save(parser.parse_args().output, transfer())
