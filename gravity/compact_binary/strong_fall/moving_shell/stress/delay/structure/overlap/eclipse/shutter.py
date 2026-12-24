"""Bound a first-harmonic Doppler signal for every permitted equal-weight exposure selection."""

import csv
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import accumulate
from math import cos, fsum, pi, sin, sqrt
from pathlib import Path

from .... import hot_star

EXPOSURES = Path(__file__).with_name("exposures.csv")
EPHEMERIDES = {
    "Burdge 2019": (2458305.6827886, 414.7915404, -2.373e-11),
    "Shaw ground timing": (2459342.47656626, float(hot_star.P), -float(hot_star.LOSS)),
}


def phase(bjd, epoch, period, pdot):
    elapsed = (bjd - epoch) * 86400 / period
    cycles = 2 * elapsed / (1 + sqrt(1 + 2 * pdot * elapsed))
    return cycles % 1


def trimmed(values, missing):
    """Exact mean extrema for each number of deletions, retaining at least one observation."""
    ordered = sorted(values)
    if not ordered or missing < 0:
        raise ValueError("A populated window and nonnegative deletion budget are required.")
    total = fsum(ordered)
    largest = accumulate(reversed(ordered), initial=0.0)
    smallest = accumulate(ordered, initial=0.0)
    return [
        ((total - next(largest)) / (len(ordered) - k), (total - next(smallest)) / (len(ordered) - k))
        for k in range(min(missing, len(ordered) - 1) + 1)
    ]


def pair_interval(a, b, missing):
    bounds_a = trimmed(a, missing)
    bounds_b = trimmed(b, missing)
    # Opposite bins are disjoint. At most the same total number of exposures can be lost.
    combinations = [
        (x, y) for i, x in enumerate(bounds_a) for j, y in enumerate(bounds_b) if i + j <= missing
    ]
    return (min((x[0] - y[1]) / 2 for x, y in combinations), max((x[1] - y[0]) / 2 for x, y in combinations))


def model(frames, ephemeris, width, missing):
    epoch, period, pdot = ephemeris
    windows = [[] for _ in range(12)]
    for bjd, duration in frames:
        p = phase(bjd, epoch, period, pdot)
        local_period = period * sqrt(1 + 2 * pdot * (bjd - epoch) * 86400 / period)
        half_angle = pi * duration / local_period
        shutter = sin(half_angle) / half_angle
        for i, window in enumerate(windows):
            if abs((p - i / 12 + 0.5) % 1 - 0.5) <= width / 2:
                window.append((sin(2 * pi * p) * shutter, cos(2 * pi * p) * shutter))
    pairs = []
    for index, (first, second) in enumerate(zip(windows[:6], windows[6:], strict=True)):
        row = dict(bin=index, counts=[len(first), len(second)])
        for k, basis in enumerate(("sine", "cosine")):
            a, b = [v[k] for v in first], [v[k] for v in second]
            row["all_" + basis] = (fsum(a) / len(a) - fsum(b) / len(b)) / 2
            row[basis + "_range"] = pair_interval(a, b, missing)
        pairs.append(row)
    return pairs


@cache
def audit():
    with EXPOSURES.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    requested = [
        r
        for r in rows
        if (r["kind"], r["grism"], r["binning"], r["requested_s"]) == ("object", "600/4000", "4,4", "52")
    ]
    science = [r for r in requested if r["seconds"] == "52"]
    frames = [(float(r["bjd_tdb_mid"]), float(r["seconds"])) for r in science]
    reported = 317
    if len({r["koaid"] for r in rows}) != len(rows) or len(frames) < reported:
        raise ValueError("The archive extraction cannot support the reported exposure count.")
    missing = len(frames) - reported
    models = []
    for name, ephemeris in EPHEMERIDES.items():
        widths = {"centres span a third": 1 / 3, "full shutters span a third": 1 / 3 - 52 / ephemeris[1]}
        for convention, width in widths.items():
            models.append(
                dict(
                    ephemeris=name,
                    window=convention,
                    centre_width=width,
                    pairs=model(frames, ephemeris, width, missing),
                )
            )
    extra_frames = [(float(r["bjd_tdb_mid"]), float(r["seconds"])) for r in requested if r["seconds"] != "52"]
    short_control = []
    for item in models:
        pairs = model(
            frames + extra_frames,
            EPHEMERIDES[item["ephemeris"]],
            item["centre_width"],
            missing + len(extra_frames),
        )
        short_control.append(
            dict(ephemeris=item["ephemeris"], window=item["window"], quadrature_range=pairs[3]["sine_range"])
        )
    return dict(
        records=len(rows),
        objects=len(frames),
        paper_count=reported,
        unknown_selection=missing,
        requested_52=len(requested),
        short_exposure_control=short_control,
        nights=dict(Counter(r["utc_start"][:10] for r in science)),
        exposure_sha256=sha256(EXPOSURES.read_bytes()).hexdigest(),
        models=models,
    )
