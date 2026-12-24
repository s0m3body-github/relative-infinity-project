"""From the published J0348 FORS2 archive to local-sky-subtracted spectra and arc solutions."""

import argparse
import json
import subprocess
from collections import defaultdict
from functools import lru_cache
from io import BytesIO
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from astropy.io import fits
from scipy.ndimage import gaussian_filter, median_filter
from scipy.optimize import least_squares
from scipy.signal import find_peaks
from scipy.special import erf

from simulator.comparison import rows

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
SCALE = 0.25  # arcsec per binned spatial pixel
C = 299792.458


def read_image(path):
    data = path.read_bytes()
    if data.startswith(b"\x1f\x9d"):
        data = subprocess.check_output(["uncompress", "-c", str(path)])
    return fits.open(BytesIO(data), memmap=False)


def download(url, path):
    if path.exists():
        return
    for attempt in range(3):
        try:
            with urlopen(url, timeout=60) as f:
                data = f.read()
            if not (data.startswith(b"SIMPLE") or data.startswith(b"\x1f\x9d")):
                raise ValueError(f"Unexpected FITS format for {url}")
            temp = path.with_suffix(path.suffix + ".part")
            temp.write_bytes(data)
            temp.replace(path)
            return
        except OSError:
            if attempt == 2:
                raise


def associations(out, raw_ids):
    directory = out / "cal"
    directory.mkdir(parents=True, exist_ok=True)
    by_frame = defaultdict(lambda: defaultdict(list))
    for row in rows(PARENT / "raw-calibrations.csv"):
        key = row["category"]
        if key not in ("BIAS", "LAMP_LSS", "SCREEN_FLAT_LSS", "MASTER_LINECAT"):
            continue
        identifiers = set(row["science_dp_ids"].split()) & raw_ids
        if not identifiers:
            continue
        url = row["access_url"]
        path = directory / url.split("/")[-1]
        download(url, path)
        for dp in identifiers:
            by_frame[dp][key].append(path)
    return by_frame


@lru_cache(maxsize=3)
def master_bias(files):
    return np.median([read_image(p)[0].data for p in files], axis=0).astype("float32")


@lru_cache(maxsize=3)
def master_flat(files, bias_files):
    bias = master_bias(bias_files)
    stack = [read_image(p)[0].data - bias for p in files]
    flat = np.median([x / np.median(x[50:800, 400:1600]) for x in stack], axis=0)
    # Remove the lamp spectral energy distribution and long-slit illumination. Science
    # coverage is confined to the illuminated strip, well inside the flat boundaries.
    smooth = gaussian_filter(flat, (4, 15))
    gain = np.divide(flat, smooth, out=np.ones_like(flat), where=smooth > 0.01)
    return np.where((gain > 0.65) & (gain < 1.4), gain, np.nan)


def trace(image, centre):
    x = np.arange(image.shape[1])
    y = np.arange(centre - 13, centre + 14)
    centres = []
    widths = []
    columns = []
    for group in np.array_split(x, 20):
        prof = np.nanmedian(image[y[:, None], group], axis=1)
        bg = np.nanmedian(prof[[0, 1, 2, -1, -2, -3]])
        height = np.nanmax(prof) - bg
        if height <= 0:
            continue
        mask = np.isfinite(prof)

        def residual(p):
            mu, sigma, peak, zero = p
            return (
                peak * np.exp(-0.5 * ((y[mask] - mu) / sigma) ** 2) + zero - prof[mask]
            ) / max(height, 1)

        fit = least_squares(
            residual,
            (centre, 1.7, height, bg),
            bounds=([centre - 7, 0.6, 0, -np.inf], [centre + 7, 5, np.inf, np.inf]),
            loss="soft_l1",
            f_scale=0.025,
        )
        centres.append(fit.x[0])
        widths.append(fit.x[1])
        columns.append(np.mean(group))

    def smooth(vals, degree):
        cols = np.array(columns)
        vals = np.array(vals)
        keep = np.ones(len(vals), bool)
        for _ in range(3):
            poly = np.polynomial.Polynomial.fit(cols[keep], vals[keep], degree)
            err = vals - poly(cols)
            keep = np.abs(err - np.median(err)) < max(
                0.16, 4 * 1.4826 * np.median(abs(err - np.median(err)))
            )
        return poly(x)

    return smooth(centres, 2), np.clip(smooth(widths, 1), 0.6, 5)


def extract(image, trace_y, gain, ron, aperture):
    # Disjoint sky strips above and below estimate a linear local sky background.
    nx = image.shape[1]
    x = np.arange(nx)
    middle = np.rint(trace_y).astype(int)
    offsets = np.arange(-29, 30)
    pixels = image[middle + offsets[:, None], x]
    strips = [
        pixels[(offsets >= a) & (offsets <= b)] for a, b in ((-28, -13), (13, 28))
    ]
    sky_left, sky_right = [np.nanmedian(v, axis=0) for v in strips]
    sky = (sky_right + sky_left) / 2 + (sky_right - sky_left) * offsets[:, None] / 41
    width = np.abs(middle + offsets[:, None] - trace_y) <= aperture
    good = np.isfinite(pixels)
    net = np.where(width & good, pixels - sky, 0).sum(axis=0)
    size = width.sum(axis=0)
    photons = np.where(
        width & good, np.maximum(pixels, 0) / gain + (ron / gain) ** 2, 0
    ).sum(axis=0)
    sky_noise = np.maximum((sky_left + sky_right) / 2, 0) / gain + (ron / gain) ** 2
    var = photons + size**2 * np.pi * sky_noise / (2 * 32)
    bad = np.any(width & ~good, axis=0)
    return np.where(bad, np.nan, net), np.where(bad, np.inf, var)


def arc_solution(arc, position, catalogue):
    x = np.arange(arc.shape[1])
    centres = np.rint(position).astype(int)
    f = np.median(arc[centres + np.arange(-4, 5)[:, None], x], axis=0)
    peaks, _ = find_peaks(f, prominence=80, distance=4)
    # Widely separated, individually identifiable Cd, Hg and He features in this grism.
    anchors = [
        (254, 3888.643),
        (491, 4046.563),
        (936, 4358.328),
        (1372, 4678.149),
        (1911, 5085.822),
    ]
    pix = [min(peaks, key=lambda k: abs(k - guess)) for guess, _ in anchors]
    guess = np.polynomial.Polynomial.fit(pix, [w for _, w in anchors], 3)
    fits_used = []
    for wave in catalogue:
        k = min(peaks, key=lambda j: abs(guess(j) - wave))
        if abs(guess(k) - wave) > 2.0 or k < 8 or k >= len(f) - 8:
            continue
        xx = x[k - 7 : k + 8]
        yy = f[k - 7 : k + 8].astype(float)
        # Exclude clipped cores from the centroid, and use unsaturated arcs for the width.
        use = yy < 63000
        bg = np.median([*yy[:2], *yy[-2:]])
        height = max(np.max(yy) - bg, 1)

        def profile(p):
            mu, w, sigma, amp, zero = p
            z = (xx[use] - mu) / (np.sqrt(2) * sigma)
            d = w / (2 * np.sqrt(2) * sigma)
            return (zero + amp * (erf(z + d) - erf(z - d)) / 2 - yy[use]) / height

        fit = least_squares(
            profile,
            (k, 4, 1, height, bg),
            bounds=([k - 2, 1, 0.3, 0, -np.inf], [k + 2, 9, 3, 2e5, np.inf]),
        )
        mu, w, sigma = fit.x[:3]
        fits_used.append((float(wave), mu, w, sigma, height, not use.all()))
    data = np.array(fits_used)
    keep = np.ones(len(data), bool)
    for _ in range(3):
        poly = np.polynomial.Polynomial.fit(data[keep, 1], data[keep, 0], 4)
        residual = data[:, 0] - poly(data[:, 1])
        keep = np.abs(residual) < max(
            0.12,
            4 * 1.4826 * np.median(abs(residual[keep] - np.median(residual[keep]))),
        )
    if keep.sum() < 10 or np.min(np.diff(poly(x))) <= 0:
        raise ValueError("Insufficient independent arc lines")
    narrow = keep & (data[:, 4] > 700) & (data[:, 5] == 0)
    return poly(x), {
        "arc_rms_A": float(np.sqrt(np.mean(residual[keep] ** 2))),
        "narc": int(keep.sum()),
        "slit_width_pix": float(np.median(data[narrow, 2])),
        "optical_sigma_pix": float(np.median(data[narrow, 3])),
        "lines": [
            [float(a), float(b), float(c)]
            for a, b, c in zip(data[keep, 0], data[keep, 1], residual[keep])
        ],
    }


def identify(image):
    centres = []
    for a, b in ((60, 111), (425, 475)):
        profile = np.nanmedian(image[a:b, 850:1100], axis=1)
        highpass = profile - median_filter(profile, 31)
        centres.append(int(np.nanargmax(highpass) + a))
    return centres


def prepare(out, archive):
    frames = [
        r for r in rows(PARENT / "raw-frames.csv") if r["detector"] == "Norma III"
    ]
    calib = associations(out, {r["dp_id"] for r in frames})
    meta = []
    packed = defaultdict(list)
    for r in frames:
        dp = r["dp_id"]
        cs = calib[dp]
        bias_files = tuple(sorted(cs["BIAS"]))
        flat_files = tuple(sorted(cs["SCREEN_FLAT_LSS"]))
        with read_image(archive / "raw" / (dp + ".fits.Z")) as hd:
            im = hd[0].data.astype("float32")
            h = hd[0].header
        gain = float(h["ESO DET OUT1 CONAD"])
        ron = float(h["ESO DET OUT1 RON"])
        im = (im - master_bias(bias_files)) / master_flat(flat_files, bias_files)
        with read_image(cs["MASTER_LINECAT"][0]) as hd:
            catalogue = hd[1].data["WLEN"].copy()
        with read_image(cs["LAMP_LSS"][0]) as hd:
            arc = hd[0].data.copy()
        rec = {
            "id": int(r["exposure_id"]),
            "airmass": float(h["ESO TEL AIRM START"]),
            "gain": gain,
            "ron": ron,
        }
        for name, centre in zip(("wd", "comparison"), identify(im), strict=True):
            centre_y, sigma = trace(im, centre)
            wave, diagnostics = arc_solution(arc, centre_y, catalogue)
            rec[name] = dict(
                diagnostics,
                y=float(np.median(centre_y)),
                seeing_fwhm_arcsec=float(2.355 * SCALE * np.median(sigma)),
            )
            packed[name + "_sigma"].append(sigma)
            packed[name + "_wave"].append(wave)
            for aperture in (5, 8):
                flux, var = extract(im, centre_y, gain, ron, aperture)
                packed[f"{name}_flux{aperture}"].append(flux)
                packed[f"{name}_var{aperture}"].append(var)
        meta.append(rec)
    np.savez_compressed(out / "extracted.npz", **packed)
    (out / "extraction.json").write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/j0348-spectra"))
    parser.add_argument(
        "--archive", type=Path, default=Path("build/directional-stress")
    )
    args = parser.parse_args()
    prepare(args.out, args.archive)
