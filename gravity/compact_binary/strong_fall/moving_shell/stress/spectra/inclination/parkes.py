"""Look for leakage of orbital decay into the Parkes fitted projected axis on its observing dates."""

import csv
from collections import defaultdict
from datetime import datetime, timezone

import astropy.units as u
import numpy as np
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers
from PIL import Image

from . import orbit

PERIOD = 0.102424062722
TASC = 56000.084771047
PBDOT = -2.17e-13


def observing_runs(manifest):
    groups = defaultdict(list)
    with manifest.open() as stream:
        for row in csv.DictReader(stream):
            if (
                row["obs_mode"] == "PSR"
                and row["backend"] == "Medusa"
                and row["filename"].endswith(".rf")
            ):
                # Band splits and files on either side of midnight belong to one run.
                key = "_".join(row["filename"].removesuffix(".rf").split("_")[:3])
                stamp = datetime.strptime(key, "uwl_%y%m%d_%H%M%S").replace(
                    tzinfo=timezone.utc
                )
                start = 40587 + stamp.timestamp() / 86400
                stop = (
                    int(row["stt_imjd"])
                    + (int(row["stt_smjd"]) + float(row["obs_length"]) / 1000) / 86400
                )
                groups[key].append((start, stop))
    return [
        (key, rows[0][0], max(s for _, s in rows))
        for key, rows in sorted(groups.items())
    ]


def dates(runs, figure):
    image = np.asarray(Image.open(figure), dtype=float)
    assert image.shape[:2] == (1197, 1367)
    blue = image[419:560, :, 2] - image[419:560, :, 0]
    matches = []
    for key, start, end in runs:
        if not 58486 <= int(start) <= 59470:
            continue
        x = round(149.5 + (start - 58486) * (659 - 149.5) / (59470 - 58486))
        strip = blue[:, x - 1 : x + 2]
        if strip.max() < 100:
            continue
        # The published raster does not split two visits on MJD 58639.
        matches.append((key, start, end))
    return sorted(matches, key=lambda s: s[1])


def leakage(mjd):
    iers.conf.auto_download = False
    parkes = EarthLocation.from_geocentric(-4554231.5, 2816759.1, -3454036.3, unit=u.m)
    clock = Time(mjd, format="mjd", scale="utc", location=parkes)
    sky = SkyCoord("03h48m43.64s", "+04d32m11.46s")
    t = (clock.tdb + clock.light_travel_time(sky, ephemeris="builtin")).mjd
    phi = 2 * np.pi * np.remainder((t - TASC) / PERIOD, 1)
    yr = (t - t.mean()) / 365.25
    cols = np.array(
        [
            np.sin(phi),
            np.ones(len(t)),
            yr,
            yr**2,
            np.sin(2 * np.pi * yr),
            np.cos(2 * np.pi * yr),
            np.cos(phi),
            yr * np.cos(phi),
            np.sin(2 * phi),
            np.cos(2 * phi),
        ]
    ).T
    rate_signal = (
        -np.pi * orbit.AXIS * 1e6 * PBDOT * ((t - t.mean()) / PERIOD) ** 2 * np.cos(phi)
    )
    r, z = orbit.parameters(0.172)
    high_signal = sum(
        4 * r / 1000 * z**k * np.cos(k * (phi - np.pi / 2)) / k for k in range(3, 13)
    )
    fit = np.linalg.lstsq(
        cols, np.stack((rate_signal, high_signal), axis=1), rcond=None
    )[0]
    return dict(
        decay_to_axis_us=float(fit[0, 0]),
        higher_shapiro_to_axis_us=float(fit[0, 1]),
        unit_error_axis_sd=float(np.sqrt(np.linalg.inv(cols.T @ cols)[0, 0])),
        condition_number=float(np.linalg.cond(cols)),
    )


def run(data, figure):
    runs = observing_runs(data / "parkes-manifest.csv")
    matches = dates(runs, figure)
    # There are two separate visits on this one date. The dot gives only the date.
    ambiguous = [row for row in matches if int(row[1]) == 58639]
    unique = [row for row in matches if int(row[1]) != 58639]
    assert len(ambiguous) == 2 and len(unique) == 21
    examples = {}
    for j, row in enumerate(ambiguous):
        visits = sorted(unique + [row], key=lambda s: s[1])
        start = np.array([a for _, a, _ in visits])
        end = np.array([b for _, _, b in visits])
        for frac in (0.0, 0.5, 1.0):
            for label, span in (
                ("metadata", end - start),
                ("nominal_hour", np.full(len(end), 1.1 / 24)),
            ):
                examples[f"{j+1}_{label}_{frac}"] = leakage(start + frac * span)
    return dict(
        distinct_raw_runs=len(runs),
        in_figure_dates=len(unique) + 1,
        tick_anchor="First and last published dates 58486 and 59470, central blue markers near pixels 149.5 and 659.",
        candidate_visits=matches,
        examples=examples,
    )
