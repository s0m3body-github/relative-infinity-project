"""Reconstruct the dated York waveguide reversals from the authors' phase archive."""

import csv
import gzip
from collections import Counter, defaultdict
from datetime import datetime, timedelta
from functools import lru_cache
from math import sqrt
from typing import NamedTuple
from zoneinfo import ZoneInfo

from .extract import DATA

TORONTO = ZoneInfo("America/Toronto")
VOLTAGE = {1.99: "16.27", 2.25: "22.17", 3.22: "49.86"}
DEFLECTOR = {1.99: 37.7, 2.25: 82.5, 3.22: 120.0}


class Crossing(NamedTuple):
    offset_khz: float  # Measured frequency minus 909 MHz
    error_khz: float
    slope: float  # rad/MHz, numerically mrad/kHz
    reduced_chi2: float


class Reversal(NamedTuple):
    setup: tuple
    first: datetime
    second: datetime
    grid_size: int
    fit: Crossing

    @property
    def epoch(self):
        return self.first + (self.second - self.first) / 2


def crossing(direct, reverse):
    """Fit half the phase difference on identical carrier frequencies, thesis Eqs. 4.3–4.4."""
    if direct.keys() != reverse.keys() or len(direct) < 3:
        raise ValueError(
            "Both orientations need the same grid of at least three carriers"
        )
    points = []
    for frequency, (a, ea) in direct.items():
        b, eb = reverse[frequency]
        if min(ea, eb) <= 0:
            raise ValueError("Phase errors must be positive")
        points.append((frequency - 909, (a - b) / 2, 4 / (ea**2 + eb**2)))
    weight = sum(w for _, _, w in points)
    xbar = sum(w * x for x, _, w in points) / weight
    ybar = sum(w * y for _, y, w in points) / weight
    xx = sum(w * (x - xbar) ** 2 for x, _, w in points)
    slope = sum(w * (x - xbar) * (y - ybar) for x, y, w in points) / xx
    root = xbar - ybar / slope
    se = sqrt(1 / weight + (root - xbar) ** 2 / xx) / abs(slope)
    chi = sum(w * (y - slope * (x - root)) ** 2 for x, y, w in points)
    return Crossing(1000 * root, 1000 * se, slope, chi / (len(points) - 2))


@lru_cache
def reversals():
    by_start = defaultdict(list)
    with gzip.open(DATA / "fosof.csv.gz", "rt", newline="") as stream:
        reader = csv.reader(stream)
        next(reader)
        for row in reader:
            by_start[row[7]].append(row)
    by_setup = defaultdict(list)
    for stamp, rows in sorted(by_start.items()):
        r = rows[0]
        setup = (int(r[0]), float(r[1]), int(r[2]))
        if any((x[:3], x[6]) != (r[:3], r[6]) for x in rows):
            raise ValueError("A start time contains different spectrometer settings")
        if any(
            float(x[3]) != 1
            or float(x[4]) != 0.25
            or float(x[5]) != DEFLECTOR[setup[1]]
            or x[8] != "off"
            or float(x[9]) != 0
            for x in rows
        ):
            continue  # Entire interleaved pressure, flow, deflector or quench control
        time = datetime.strptime(stamp, "%y%m%d-%H%M%S").replace(tzinfo=TORONTO)
        spectrum = {float(x[10]): (float(x[11]), float(x[12])) for x in rows}
        if len(spectrum) != len(rows):
            raise ValueError("Repeated carrier in a single orientation")
        by_setup[setup].append((time, int(r[6]), spectrum))
    pairs = []
    for setup, runs in sorted(by_setup.items()):
        for first, second in zip(runs[::2], runs[1::2], strict=True):
            spectra = {r[1]: r[2] for r in (first, second)}
            if spectra.keys() != {0, 180} or second[0] - first[0] > timedelta(hours=5):
                raise ValueError("Consecutive runs do not form an immediate reversal")
            pairs.append(
                Reversal(
                    setup,
                    first[0],
                    second[0],
                    len(spectra[0]),
                    crossing(spectra[0], spectra[180]),
                )
            )
    return tuple(pairs)


@lru_cache
def installations():
    """Consecutive waveguide separations in the full phase archive, including control runs."""
    with gzip.open(DATA / "fosof.csv.gz", "rt", newline="") as stream:
        r = csv.reader(stream)
        next(r)
        starts = sorted({(x[7], int(x[0])) for x in r})
    visits = []
    for stamp, d in starts:
        if not visits or d != visits[-1]["separation_cm"]:
            visits.append({"separation_cm": d, "first": stamp, "last": stamp})
        visits[-1]["last"] = stamp
    return visits


def audit():
    with (DATA / "thesis_b1.csv").open(newline="") as stream:
        published = list(csv.DictReader(stream))
    errors = defaultdict(list)
    for pair, row in zip(reversals(), published, strict=True):
        d, v, e = pair.setup
        assert (str(d), VOLTAGE[v], str(e)) == (
            row["separation_cm"],
            row["voltage_kv"],
            row["field_v_cm"],
        )
        for key, observed, field in (
            ("centre_difference_khz", pair.fit.offset_khz, "offset_from_909mhz_khz"),
            ("error_difference_khz", pair.fit.error_khz, "se_khz"),
            ("reduced_chi2_difference", pair.fit.reduced_chi2, "reduced_chi2"),
            ("slope_difference_rad_per_mhz", pair.fit.slope, "slope_mrad_per_khz"),
        ):
            errors[key].append(abs(observed - float(row[field])))
    return {
        "pairs": len(published),
        "settings": len({p.setup for p in reversals()}),
        "grid_sizes": dict(sorted(Counter(p.grid_size for p in reversals()).items())),
        **{"max_" + key: max(values) for key, values in errors.items()},
    }
