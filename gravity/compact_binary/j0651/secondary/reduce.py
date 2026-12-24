"""Extract the two ESI prism nights with a traced aperture and local HgNe/Xe dispersion."""

import argparse
import csv
from pathlib import Path

import numpy as np
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy import units as u
from scipy.ndimage import gaussian_filter1d, map_coordinates

# Sample the continuous blue stellar trace. The x=225 detector defect lies outside the fit.
X = np.arange(245, 695)
CENTRES = (4101.734, 4340.472, 4861.333)
# Hg, Xe and Ne air wavelengths at the higher stellar trace in the first window.
LAMP = np.array(
    [4046.563, 4077.837, 4358.328, 4671.226, 4916.068, 5330.778, 5400.562, 5460.735]
)
SEEDS = np.array([239.0, 255.0, 377.0, 484.0, 551.0, 643.0, 656.0, 667.0])
ANGLE = 0.125  # measured horizontal displacement per spatial row, blue prism
SITE = EarthLocation.from_geodetic(-155.4783 * u.deg, 19.8283 * u.deg, 4160 * u.m)
STAR = SkyCoord(102.888908 * u.deg, 28.739825 * u.deg)


def trace(frame):
    xs = np.arange(270, 690, 25)
    offsets = []
    peak_snr = []
    for x in xs:
        y0 = round(150 + 0.125 * (x - 500))
        data = frame[y0 - 18 : y0 + 19, x - 10 : x + 11]
        profile = np.median(data - np.median(data, axis=0), axis=1)
        smooth = gaussian_filter1d(profile, 1.4)
        top = 7 + np.argmax(smooth[7:-7])
        w = np.maximum(0, smooth[top - 4 : top + 5] - np.median(smooth[[0, 1, -2, -1]]))
        offsets.append(y0 - 18 + top + np.average(np.arange(-4, 5), weights=w + 1e-8))
        peak_snr.append(max(smooth[top], 0.5))
    poly = np.polynomial.Polynomial.fit(xs, offsets, 2, w=np.sqrt(peak_snr))
    good = np.abs(poly(xs) - offsets) < 3.5
    if sum(good) < 6:
        raise ValueError("Stellar trace lost")
    return np.polynomial.Polynomial.fit(
        xs[good], np.array(offsets)[good], 2, w=np.sqrt(np.array(peak_snr)[good])
    )


def rectified(frame, centre, x, offsets):
    dy = np.asarray(offsets)[:, None]
    xx = x[None, :] - ANGLE * dy
    yy = centre(x)[None, :] + dy
    return map_coordinates(frame, [yy, xx], order=1, mode="nearest")


def extract(frame, centre, half=6):
    dy = np.arange(-22, 23)
    image = rectified(frame, centre, X, dy)
    sides = image[np.abs(dy) >= 13]
    sky = np.median(sides, axis=0)
    ap = np.abs(dy) <= half
    counts = (image[ap] - sky).sum(axis=0)
    # Empirical variance per rectified pixel and Poisson contribution in ADU.
    sd = np.maximum(1.0, 1.4826 * np.median(np.abs(sides - sky), axis=0))
    smooth_var = gaussian_filter1d(sd**2, 2)
    variance = (
        ap.sum() * (1 + np.pi / 2 * ap.sum() / len(sides)) * smooth_var
        + np.maximum(counts, 0.0) / 1.3
    )
    return counts, variance


def lamp_centroids(frame, centre, shift):
    centres, widths = [], []
    for seed in SEEDS + shift:
        x = np.arange(round(seed) - 6, round(seed) + 7)
        data = np.median(rectified(frame, centre, x, np.arange(-5, 6)), axis=0)
        top = np.argmax(data[2:-2]) + 2
        w = np.maximum(0, data[top - 2 : top + 3] - np.median(data[[0, 1, -2, -1]]))
        coord = x[top - 2 : top + 3]
        mu = np.average(coord, weights=w + 1e-9)
        centres.append(mu)
        widths.append(np.sqrt(np.average((coord - mu) ** 2, weights=w + 1e-9)))
    return np.array(centres), np.array(widths)


def solve_wave(centroids):
    # The prism is close to linear in inverse squared wavelength. Invert only on the measured span.
    poly = np.polynomial.Polynomial.fit((5000 / LAMP) ** 2, centroids, 3)
    residual = poly((5000 / LAMP) ** 2) - centroids
    grid = np.linspace(3970, 5800, 6000)
    return np.interp(X, poly((5000 / grid) ** 2), grid), residual


def observations(root, out, other=False):
    iers.conf.auto_download = False
    groups = []
    metadata = []
    arc_rows = []
    for night in ("20110903", "20110904"):
        if other and night == "20110904":
            continue
        science, lamps = [], []
        for f in sorted(root.glob(f"ES.{night}.*.fits")):
            h = fits.getheader(f)
            utc = h["DATE-OBS"] + "T" + h["UTC"]
            (lamps if h["KOAIMTYP"] == "arclamp" else science).append((utc, f))
        if (len(science), len(lamps)) != (
            (214, 3) if night.endswith("03") else (240, 6)
        ):
            raise ValueError(f"Incomplete night {night}")
        ts = (
            Time([utc for utc, _ in science], format="isot", scale="utc", location=SITE)
            + 7.5 * u.s
        )
        t_lamp = Time([utc for utc, _ in lamps], format="isot", scale="utc") + 0.5 * u.s
        bary = (ts.tdb + ts.light_travel_time(STAR)).jd
        rv = STAR.radial_velocity_correction(obstime=ts).to_value(u.km / u.s)
        # Interpolate each identified line between bracketing lamps. Adjust the arc trace to the object.
        arc_images = [fits.getdata(f).astype(float) for _, f in lamps]
        shift = (-12 if night.endswith("04") else 0) + (9 if other else 0)
        for j, ((_, f), t) in enumerate(zip(science, ts)):
            frame = fits.getdata(f).astype(float)
            centre = trace(frame) - (73 if other else 0)
            k = np.searchsorted(t_lamp.mjd, t.mjd)
            a, b = max(k - 1, 0), min(k, len(lamps) - 1)
            w = (
                ((t.mjd - t_lamp.mjd[a]) / (t_lamp.mjd[b] - t_lamp.mjd[a]))
                if b != a
                else 0
            )
            ac, aw = lamp_centroids(arc_images[a], centre, shift)
            bc, bw = lamp_centroids(arc_images[b], centre, shift)
            wave, resid = solve_wave((1 - w) * ac + w * bc)
            counts, var = extract(frame, centre)
            wide, wvar = extract(frame, centre, half=9)
            # Convert observer-frame air wavelengths to barycentric wavelengths to first order.
            groups.append((wave * (1 + rv[j] / 299792.458), counts, var, wide, wvar))
            metadata.append(
                (
                    f.name,
                    bary[j],
                    rv[j],
                    centre(500),
                    max(abs(resid)),
                    np.median((1 - w) * aw + w * bw),
                )
            )
            if j in (0, len(science) // 2, len(science) - 1):
                arc_rows.append((f.name, *resid))
    prefix = "comparison" if other else "esi"
    with (out / (prefix + "-exposures.csv")).open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "koaid",
                "mid_bjd_tdb",
                "barycentric_rv_kms",
                "trace_y_at_x500",
                "max_arc_resid_pix",
                "median_arc_sigma_pix",
            ]
        )
        writer.writerows(metadata)
    with (out / (prefix + "-lamps.csv")).open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["koaid", *LAMP])
        writer.writerows(arc_rows)
    wave, flux, var, wide, wvar = np.array(groups).transpose(1, 0, 2)
    np.savez_compressed(
        out / (prefix + ".npz"),
        wave=wave,
        flux=flux,
        variance=var,
        wide=wide,
        wide_variance=wvar,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--other-trace", action="store_true")
    a = p.parse_args()
    observations(a.out / "raw", a.out, a.other_trace)
