"""Reproduce the two Gemini programmes and measure differential flux on the central CCD."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from functools import lru_cache, partial
from hashlib import md5
from pathlib import Path
import tempfile
from urllib.request import urlopen
import warnings

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import FITSFixedWarning, WCS
from scipy.ndimage import gaussian_filter, median_filter

from ..reduce import STAR

HERE = Path(__file__).parent
SITE = EarthLocation.from_geodetic(-155.4691 * u.deg, 19.8238 * u.deg, 4213 * u.m)
# Target, Hermes comparison, and three isolated unsaturated control stars on CCD 2.
OFFSETS = np.array([[0, 0], [21.6, 51.4], [-119, -55], [-59, -224], [-48, 252]])
RADII = (3.5, 5.0, 7.0)
SUBPIX = (np.arange(8) + 0.5) / 8 - 0.5


def manifest():
    with (HERE / "data/gemini-files.csv").open() as stream:
        return list(csv.DictReader(stream))


def fetch(row, raw):
    name = row["filename"]
    path = raw / name
    if not path.exists():
        with urlopen("https://archive.gemini.edu/file/" + name, timeout=90) as network:
            content = network.read()
        if md5(content).hexdigest() != row["md5_compressed"]:
            raise ValueError(f"Corrupt download for {name}")
        with tempfile.NamedTemporaryFile(dir=raw, delete=False) as temp:
            temp.write(content)
        Path(temp.name).replace(path)
    if (
        path.stat().st_size != int(row["bytes"])
        or md5(path.read_bytes()).hexdigest() != row["md5_compressed"]
    ):
        raise ValueError(f"Archive checksum mismatch for {name}")


@lru_cache(maxsize=4)
def flatfield(file):
    with fits.open(file) as h:
        flat = np.hstack([h["SCI", j].data for j in (4, 3)])
        flags = np.hstack([h["DQ", j].data for j in (4, 3)])
        return flat, flags


def aperture(image, bad, x, y):
    # Recenter from the intensity near the point-spread function, then integrate circular pixels.
    ix, iy = round(x), round(y)
    patch = image[iy - 18 : iy + 19, ix - 18 : ix + 19]
    flags = bad[iy - 18 : iy + 19, ix - 18 : ix + 19]
    smooth = gaussian_filter(patch, 1.0)
    py, px = np.unravel_index(np.argmax(smooth[11:26, 11:26]), (15, 15))
    cx, cy = px + 11.0, py + 11.0
    yy, xx = np.indices(patch.shape)
    for _ in range(3):
        dist = (xx - cx) ** 2 + (yy - cy) ** 2
        sky = np.median(patch[(dist > 100) & (dist < 225) & ~flags])
        weight = np.where((dist <= 16) & ~flags, np.maximum(0, patch - sky), 0.0)
        if weight.sum() == 0:
            raise ValueError("Point source lost")
        cx, cy = (xx * weight).sum() / weight.sum(), (yy * weight).sum() / weight.sum()
    dist = (xx - cx) ** 2 + (yy - cy) ** 2
    sky_pixels = patch[(dist > 100) & (dist < 225) & ~flags]
    sky = np.median(sky_pixels)
    sd = max(1.0, 1.4826 * np.median(abs(sky_pixels - sky)))
    r2 = (xx[None, None, :, :] + SUBPIX[:, None, None, None] - cx) ** 2 + (
        yy[None, None, :, :] + SUBPIX[None, :, None, None] - cy
    ) ** 2
    values = []
    for rad in RADII:
        fraction = (r2 <= rad * rad).mean(axis=(0, 1))
        flux = np.sum(fraction * (patch - sky))
        var = np.sum(
            fraction**2 * (np.maximum(0.0, patch - sky) + sd**2)
        ) + fraction.sum() ** 2 * np.pi * sd**2 / (2 * len(sky_pixels))
        values.extend((round(float(flux), 4), round(float(np.sqrt(var)), 4)))
    return values, (ix + cx - 18, iy + cy - 18), int(np.sum(flags & (dist <= 49)))


def extract_one(row, raw, flats):
    warnings.simplefilter("ignore", FITSFixedWarning)
    flat, flags = flatfield(raw / flats[row["program"], row["filter"]])
    with fits.open(raw / row["filename"]) as h:
        hdr = h[0].header
        # The January target straddles the serial amplifier boundary on one physical CCD.
        images = []
        for j in (4, 3):
            amp = h[j].data.astype(float)
            data, overscan = (
                (amp[:, :256], amp[:, 256:]) if j == 4 else (amp[:, 32:], amp[:, :32])
            )
            bias = median_filter(np.median(overscan, axis=1), size=9)
            images.append((data - bias[:, None]) * h[j].header["GAIN"])
        image = np.hstack(images) / np.maximum(flat, 0.1)
        seed = WCS(h[4].header).all_world2pix([[STAR.ra.deg, STAR.dec.deg]], 0)[0]
        vals = []
        pos = []
        bad = []
        for dx, dy in OFFSETS:
            v, xy, n = aperture(image, (flags != 0) | (flat < 0.1), *(seed + [dx, dy]))
            vals.extend(v)
            pos.append(xy)
            bad.append(n)
        return [
            row["filename"],
            hdr["DATE-OBS"] + "T" + hdr["UTSTART"],
            float(hdr["EXPTIME"]),
            row["filter"],
            float(hdr["AIRMASS"]),
            *np.round(pos[0], 3),
            *bad,
            *vals,
            hdr["UT"],
            round(pos[0][0] - pos[1][0], 5),
            round(pos[0][1] - pos[1][1], 5),
        ]


def extract(out, workers):
    iers.conf.auto_download = False
    rows = manifest()
    flats = {
        (r["program"], r["filter"]): r["filename"] for r in rows if r["kind"] == "flat"
    }
    with ProcessPoolExecutor(workers) as pool:
        output = list(
            pool.map(
                partial(extract_one, raw=out / "raw", flats=flats),
                [r for r in rows if r["kind"] == "science"],
                chunksize=12,
            )
        )
    shutter = Time([r[1] for r in output], scale="utc", location=SITE)
    mid = shutter + np.array([r[2] for r in output]) * 0.5 * u.s
    bjd = (mid.tdb + mid.light_travel_time(STAR)).jd
    with (out / "gemini-photometry.csv").open("w", newline="") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(
            [
                "filename",
                "utstart",
                "exptime",
                "filter",
                "airmass",
                "target_x",
                "target_y",
                *[f"bad_{j}" for j in range(len(OFFSETS))],
                *[
                    f"{field}_{j}_{rad:g}"
                    for j in range(len(OFFSETS))
                    for rad in RADII
                    for field in ("flux", "error")
                ],
                "ut_sequence",
                "target_minus_ref_x",
                "target_minus_ref_y",
                "mid_bjd_tdb",
            ]
        )
        for r, t in zip(output, bjd):
            w.writerow([*r, f"{t:.10f}"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--download", action="store_true")
    p.add_argument("--workers", type=int, default=5)
    a = p.parse_args()
    if a.download:
        raw = a.out / "raw"
        raw.mkdir(parents=True, exist_ok=True)
        with ThreadPoolExecutor(a.workers) as pool:
            list(pool.map(partial(fetch, raw=raw), manifest()))
    else:
        extract(a.out, a.workers)
