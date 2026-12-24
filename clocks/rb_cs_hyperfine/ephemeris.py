"""Obtain the Earth--Sun distance at each approximate Figure 3 measurement epoch."""

import argparse
import csv
from decimal import Decimal
from pathlib import Path
from clocks.solar_potential.ephemeris import geometric_ranges
from quantum.electron_current.field_analysis import write

HERE = Path(__file__).resolve().parent


def run(output):
    with (HERE / "fountain_points.csv").open() as stream:
        days = [row["days_from_perihelion"] for row in csv.DictReader(stream)]
    dates = [str(Decimal(55199) + Decimal(d)) for d in days]
    ranges = geometric_ranges(dates)
    output.mkdir(parents=True, exist_ok=True)
    write(
        output,
        "earth_sun",
        "days_from_perihelion mjd range_au",
        zip(days, dates, ranges, strict=True),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE)
    run(parser.parse_args().output)
