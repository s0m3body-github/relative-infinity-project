"""Mercury forecast errors with arbitrary clock offset and drift on each station pair."""

import csv
from collections import defaultdict
from datetime import datetime, timedelta
from fractions import Fraction as F
from math import sqrt

from . import orbit


def affine_contrast(dates, readings):
    start, middle, end = dates
    if not start < middle < end:
        raise ValueError("The three measurement dates must be distinct and ordered.")
    fraction = F(middle - start, end - start)
    first, central, last = readings
    return central - ((1 - fraction) * first + fraction * last)


def controls():
    groups = defaultdict(list)
    for (date, tx, rx), (observed, old, gr) in orbit.station_records(F(3, 2), 1):
        groups[tx, rx].append((date, old - observed, gr - observed))
    result = []
    for (tx, rx), visits in sorted(groups.items()):
        dates, old, gr = zip(*sorted(visits), strict=True)
        record = {
            "tx": tx,
            "rx": rx,
            "passes": len(dates),
            "first": dates[0],
            "middle": None,
            "last": dates[-1],
        }
        for name, series in (("linear_clock", old), ("gr", gr)):
            record[name + "_rms_m"] = sqrt(sum(y * y for y in series) / len(series))
            record[name + "_contrast_m"] = record[name + "_floor_m"] = None
        if len(dates) >= 3:
            times = [datetime.fromisoformat(d) for d in dates]
            seconds = [(d - times[0]) // timedelta(seconds=1) for d in times]
            # Choose the interior pass nearest the calendar midpoint using only its epoch.
            j = min(
                range(1, len(dates) - 1),
                key=lambda k: abs(2 * seconds[k] - seconds[-1]),
            )
            record["middle"] = dates[j]
            for name, series in (("linear_clock", old), ("gr", gr)):
                contrast = affine_contrast(
                    (0, seconds[j], seconds[-1]), (series[0], series[j], series[-1])
                )
                record[name + "_contrast_m"] = float(contrast)
                record[name + "_floor_m"] = float(abs(contrast) / 2)
        result.append(record)
    return result


if __name__ == "__main__":
    import sys

    rows = controls()
    writer = csv.DictWriter(sys.stdout, rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
