"""Enclose each measured log-redshift/distance input using rational arithmetic."""

import argparse
import csv
import gzip
from fractions import Fraction
from functools import cache
from pathlib import Path

from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval

HERE = Path(__file__).resolve().parent
TOL = Fraction(1, 10**10)
TICKS = 10**8
LIGHT_SPEED = Fraction("299792.458")
EXCLUDED = {5037, 10302, 12384, 31586, 32512, 43423, 53805, 59808}


def certify(output):
    ln10 = log_interval(10, TOL)

    @cache
    def log_redshift(velocity):
        interval = log_interval(velocity / LIGHT_SPEED, TOL)
        # In this shell log(z) < 0 and log(10) > 0.
        return interval["low"] / ln10["low"], interval["high"] / ln10["high"]

    output.parent.mkdir(exist_ok=True, parents=True)
    max_width, count = 0, 0
    with (
        gzip.open(HERE / "cf4_vizier.tsv.gz", "rt") as stream,
        output.open("w", newline="") as dest,
    ):
        for line in stream:
            if line.startswith("PGC\t"):
                header = line.strip().split("\t")
                break
        else:
            raise ValueError("missing column names")
        next(stream)
        next(stream)
        writer = csv.writer(dest)
        writer.writerow(["PGC", "nu_lower_ticks", "nu_upper_ticks"])
        for row in csv.DictReader(stream, fieldnames=header, delimiter="\t"):
            velocity = int(row["Vcmb"])
            pgc = int(row["PGC"])
            if (
                not LIGHT_SPEED / 100 < velocity < 3 * LIGHT_SPEED / 100
                or pgc in EXCLUDED
            ):
                continue
            low, high = log_redshift(velocity)
            offset = 5 - Fraction(row["DM"].strip()) / 5
            left = (low + offset) * TICKS
            right = (high + offset) * TICKS
            lo = left.numerator // left.denominator
            hi = -(-right.numerator // right.denominator)
            assert 0 <= hi - lo <= 2
            max_width = max(max_width, hi - lo)
            writer.writerow([pgc, lo, hi])
            count += 1
    print(f"{count} galaxies; maximum enclosure width {max_width}/{TICKS} dex")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    certify(parser.parse_args().out)
