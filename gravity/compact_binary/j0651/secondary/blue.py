"""Upper sensitivity of the LRIS blue traces with arbitrary time ordering and a known primary."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.ndimage import gaussian_filter1d

from . import red, reduce, spectra
from .orbit import C_KMS
from ...strong_fall.moving_shell.stress.spectra import atmosphere

SEEDS = (771, 1020, 1276, 1310, 1373, 1601, 1903)
AIR = (4046.563, 4358.328, 4678.149, 4722.158, 4799.912, 5085.822, 5460.735)


def local_bound(wave, variance, continuum, template, k1, k2, gamma_max):
    # The normalized interpolant is piecewise linear. Bound its largest slope on
    # every segment which either Doppler argument can visit, including both ends.
    x, depth = template
    slopes = np.abs(np.diff(depth) / np.diff(x))
    vmax = (max(abs(k1), abs(k2)) + gamma_max) / C_KMS
    low = wave / (1 + vmax)
    high = wave / (1 - vmax)
    first = np.searchsorted(x, low, side="right") - 1
    last = np.searchsorted(x, high, side="left")
    if first.min() < 0 or last.max() >= len(x):
        raise ValueError("Template does not cover the full Doppler interval")
    max_slope = np.array([max(slopes[a : b + 1]) for a, b in zip(first, last)])
    delta = (
        continuum
        * spectra.FRACTION
        * abs(k1 - k2)
        * wave
        * max_slope
        / (C_KMS * (1 - vmax) ** 2)
    )
    return float(np.sum(delta**2 / variance))


def run(out, gridpath):
    iers.conf.auto_download = False
    w, t, g, models = atmosphere.load(gridpath)
    raw = atmosphere.interpolate(t, g, models)([[8700, 7.83]])[0]
    templates = [
        [spectra.synth(w, raw, c, width, s, True) for s in (1.5, 0.20)]
        for c, width in spectra.LINES
    ]
    files = sorted((out / "raw").glob("LB.*.fits"))
    arcs = []
    science = []
    for f in files:
        h = fits.getheader(f)
        ut = Time(
            h["DATE-OBS"] + "T" + h["UTC"],
            format="isot",
            scale="utc",
            location=reduce.SITE,
        )
        if h["KOAIMTYP"] == "arclamp":
            frame = fits.getdata(f, 3)
            arc_frame = frame[:, 38:310].astype(float)
            arcs.append((ut.mjd, arc_frame))
        elif h["KOAIMTYP"] == "object" and "1" not in h["LAMPS"]:
            science.append((f, ut + float(h["TTIME"]) * 0.5 * u.s))
    if (len(arcs), len(science)) != (46, 45):
        raise ValueError("Incomplete blue-arm download")
    warm = [
        d
        for _, d in arcs
        if np.max(np.median(d[1363:1384, 45:55], axis=1))
        - np.median(d[1340:1360, 45:55])
        > 500
    ]
    if not warm:
        raise ValueError("No fully illuminated Cd line on the warm lamps")
    master = np.median(warm, axis=0)
    # The recorded lamp slit illumination supplies a dispersion at every retained spatial trace.
    total = np.zeros((len(templates), 2))
    doubled = np.zeros_like(total)
    rows = []
    skipped = []
    for f, tm in science:
        d = fits.getdata(f, 3).astype(float)
        peaks = red.peaks(d, rows=slice(900, 1100), limits=(40, 293))
        if len(peaks) < 4:
            skipped.append(f.name)
            continue
        near = min(arcs, key=lambda a: abs(tm.mjd - a[0]))[1]
        rv = reduce.STAR.radial_velocity_correction(obstime=tm).to_value(u.km / u.s)
        perframe = np.zeros_like(total)
        for x in peaks:
            px = x - 38
            ma = np.median(master[:, px - 2 : px + 3], axis=1)
            arc = np.median(near[:, px - 2 : px + 3], axis=1)
            cent = [red.centroid(ma, j, 7) for j in SEEDS]
            dispersion = np.polynomial.Polynomial.fit(cent, AIR, 3)
            drift = red.centroid(arc, 1020, 8) - cent[1]
            y = np.arange(760, 1530)
            center = np.rint(x + 0.005 * (y - 1000)).astype(int)
            wave = dispersion(y - drift) * (1 + rv / C_KMS)
            sky = d[y[:, None], center[:, None] + np.r_[-10:-6, 7:11]]
            background = np.median(sky, axis=1)
            flux = (
                d[y[:, None], center[:, None] + np.arange(-4, 5)] - background[:, None]
            ).sum(axis=1)
            sd = 1.4826 * np.median(abs(sky - background[:, None]), axis=1)
            variance = (
                9
                * (1 + 9 * np.pi / 16)
                * gaussian_filter1d(np.maximum(2.0, sd) ** 2, 3)
                + np.maximum(flux, 0.0) / 1.6
            )
            for j, (c, width) in enumerate(spectra.LINES):
                mask = abs(wave - c) < width
                wing = mask & (abs(wave - c) > 0.60 * width)
                # Fixed local continuum under the line. A second calculation doubles every trace flux.
                continuum = max(0.0, np.median(flux[wing]))
                for l, tem in enumerate(templates[j]):
                    perframe[j, l] += local_bound(
                        wave[mask], variance[mask], continuum, tem, 305.0, 331.1, 200.0
                    )
        total += perframe
        doubled += 4 * perframe
        rows.append((f.name, len(peaks), *np.sqrt(perframe.sum(axis=0))))
    with (out / "blue-traces.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["koaid", "traces", "upper_distance", "sharp_upper_distance"])
        writer.writerows(rows)
    return dict(
        exposures=len(science),
        used=len(rows),
        used_traces=sum(r[1] for r in rows),
        skipped=skipped,
        warm_lamps=len(warm),
        all_lamps=len(arcs),
        light_fraction=spectra.FRACTION,
        line_sigma_A=[1.5, 0.20],
        rival_kms=[305.0, 331.1],
        max_systemic_kms=200.0,
        upper_distance=np.sqrt(total.sum(axis=0)).tolist(),
        upper_distance_doubled_continuum=np.sqrt(doubled.sum(axis=0)).tolist(),
        upper_by_line=np.sqrt(total).tolist(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--grid", type=Path, required=True)
    a = p.parse_args()
    result = run(a.out, a.grid)
    (a.out / "blue-bound.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result)
