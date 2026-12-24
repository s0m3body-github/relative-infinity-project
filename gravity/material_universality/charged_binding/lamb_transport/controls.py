"""Dated calibrations at the same 4 cm spacing and 3.22 mm/ns nominal speed."""

import csv
import gzip
from collections import defaultdict
from functools import lru_cache
from itertools import pairwise
from math import hypot
from statistics import median

from .extract import DATA


def at_ratio(points, target):
    """Interpolate generator dBm and measured sensor voltage at a fixed detector signal ratio."""
    crossings = []
    for (p0, y0, e0, v0), (p1, y1, e1, v1) in pairwise(sorted(points)):
        if y1 <= target < y0:
            w = (target - y0) / (y1 - y0)
            se = abs((p1 - p0) / (y1 - y0)) * hypot((1 - w) * e0, w * e1)
            crossings.append((p0 + w * (p1 - p0), v0 + w * (v1 - v0), se))
    if len(crossings) != 1:
        raise ValueError(
            "A unique decreasing bracket is required at the chosen response"
        )
    return crossings[0]


@lru_cache
def calibrations():
    points = defaultdict(list)
    with gzip.open(DATA / "power.csv.gz", "rt", newline="") as stream:
        r = csv.reader(stream)
        next(r)
        for d, v, stamp, arm, f, dbm, y, se, voltage, voltage_se in r:
            if d == "4" and v == "3.22":
                points[stamp, arm[0], float(f)].append(
                    tuple(map(float, (dbm, y, se, voltage)))
                )
    times = sorted({t for t, a, f in points})
    frequencies = sorted(
        set.intersection(
            *[
                {f for t, a, f in points if t == stamp and a == arm}
                for stamp in times
                for arm in "AB"
            ]
        )
    )
    changes = []
    for target in (0.8, 0.5):
        for arm in "AB":
            for later in times[1:]:
                diffs = []
                for f in frequencies:
                    early, late = (
                        at_ratio(points[t, arm, f], target) for t in (times[0], later)
                    )
                    diffs.append(
                        (
                            late[0] - early[0],
                            late[1] - early[1],
                            hypot(early[2], late[2]),
                        )
                    )
                powers, volts, errors = map(list, zip(*diffs, strict=True))
                changes.append(
                    {
                        "arm": arm,
                        "detector_ratio": target,
                        "date": later,
                        "reference": times[0],
                        "matched_carriers": len(frequencies),
                        "median_dbm_change": median(powers),
                        "min_max_dbm": [min(powers), max(powers)],
                        "median_point_error_dbm": median(errors),
                        "median_sensor_voltage_change": median(volts),
                    }
                )
    with gzip.open(DATA / "beam_speed.csv.gz", "rt", newline="") as stream:
        rows = csv.reader(stream)
        speed = sorted({(r[3], r[4]) for r in rows if r[0] == "4" and r[2] == "3.22"})
    return {
        "power_changes": changes,
        "matched_speed_pairs": [list(r) for r in speed],
        "common_mhz": [min(frequencies), max(frequencies)],
    }
