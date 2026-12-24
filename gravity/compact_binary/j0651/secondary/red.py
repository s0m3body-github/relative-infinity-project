"""Sum the spatially stepped LRIS red spectra and fit the H-alpha orbit."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.signal import find_peaks

from . import reduce, spectra
from .orbit import C_KMS
from ...strong_fall.moving_shell.stress.spectra import atmosphere

CENTRE = 6562.80
# Isolated Ne lines in air on the red amplifier illuminated by the target.
NEON = np.array([6382.991, 6402.246, 6506.528, 6532.882, 6598.953, 6678.276, 6717.043])
SEEDS = np.array([373, 391, 487, 511, 572, 645, 680])
Y = np.arange(442, 643)
GRID = np.arange(6470.0, 6655.0, 1.1)


def peaks(frame, *, rows=slice(440, 690), limits=(95, 360)):
    profile = np.median(frame[rows], axis=0)
    contrast = gaussian_filter1d(profile, 1) - median_filter(profile, 25)
    maxima, props = find_peaks(contrast, prominence=2.7, distance=11)
    idx = (maxima >= limits[0]) & (maxima <= limits[1])
    maxima, heights = maxima[idx], props["prominences"][idx]
    trains = []
    for step in (18.4, 25.7):
        for first in maxima:
            keep = np.arange(0, 12) * step + first
            positions = []
            for x in keep:
                near = np.flatnonzero(abs(maxima - x) < 2.6)
                if not len(near):
                    break
                positions.append(near[0])
            trains.append((len(positions), sum(heights[positions]), positions))
    if not trains:
        return np.array([])
    return maxima[max(trains, key=lambda trial: trial[:2])[2]]


def centroid(signal, seed, half=3):
    i = seed - half + np.argmax(signal[seed - half : seed + half + 1])
    pos = np.arange(i - 2, i + 3)
    weights = np.maximum(
        0, signal[pos] - np.median(signal[[i - 5, i - 4, i + 4, i + 5]])
    )
    return np.average(pos, weights=weights + 1e-10)


def dispersion(arc, x):
    spec = np.median(arc[:, x - 3 : x + 4], axis=1)
    pix = [centroid(spec, seed, 4) for seed in SEEDS]
    return np.polynomial.Polynomial.fit(pix, NEON, 2)


def reduce_red(out):
    iers.conf.auto_download = False
    frames = []
    arcs = []
    for f in sorted((out / "raw").glob("LR.*.fits")):
        h = fits.getheader(f)
        time = Time(
            h["DATE-OBS"] + "T" + h["UTC"],
            format="isot",
            scale="utc",
            location=reduce.SITE,
        )
        if h["KOAIMTYP"] == "arclamp":
            arcs.append((time.mjd, fits.getdata(f, 4).astype(float)))
        elif h["KOAIMTYP"] == "object" and "1" not in h["LAMPS"]:
            frames.append((f, time + h["TTIME"] * 0.5 * u.s, float(h["TTIME"])))
    if len(frames) != 47 or len(arcs) != 8:
        raise ValueError("Incomplete LRIS red science or lamp files")
    fluxes = []
    variances = []
    metadata = []
    rejected = []
    for f, t, duration in frames:
        frame = fits.getdata(f, 4).astype(float)
        traces = peaks(frame)
        if len(traces) < 5:
            rejected.append(f.name)
            continue
        mid = (t.tdb + t.light_travel_time(reduce.STAR)).jd
        rv = reduce.STAR.radial_velocity_correction(obstime=t).to_value(u.km / u.s)
        arc = min(arcs, key=lambda a: abs(t.mjd - a[0]))[1]
        counts = []
        variances_frame = []
        shifts = []
        for x in traces:
            side = np.r_[x - 10 : x - 6, x + 7 : x + 11]
            # Pixel-wise linear interpolation between the sky bands across the narrow aperture.
            background = np.median(frame[:, side], axis=1)
            zero = np.argmax(background[288:307]) + 288
            oxygen = centroid(background, zero)
            wave = dispersion(arc, x)
            offset = 6300.304 - wave(oxygen)
            shifts.append(offset)
            air = (wave(Y) + offset) * (1 + rv / C_KMS)
            count = (frame[Y, x - 4 : x + 5] - background[Y, None]).sum(axis=1)
            sky_noise = 1.4826 * np.median(
                abs(frame[:, side] - background[:, None]), axis=1
            )
            var = (
                9
                * (1 + 9 * np.pi / 16)
                * gaussian_filter1d(np.maximum(2.0, sky_noise) ** 2, 3)[Y]
                + np.maximum(0, count) / 1.2
            )
            counts.append(np.interp(GRID, air, count))
            variances_frame.append(np.interp(GRID, air, var))
        # Sum the measured stellar counts. Keep spike rejection independent of orbital phase.
        counts = np.array(counts)
        variances_frame = np.array(variances_frame)
        smooth = median_filter(counts, size=(1, 7))
        spikes = (counts - smooth) > 7 * np.sqrt(variances_frame)
        fluxes.append(np.sum(np.where(spikes, smooth, counts), axis=0))
        variances.append(variances_frame.sum(axis=0))
        metadata.append(
            (
                f.name,
                mid,
                duration,
                len(traces),
                min(traces),
                max(traces),
                np.median(shifts),
            )
        )
    with (out / "lris-exposures.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "koaid",
                "mid_bjd_tdb",
                "duration_s",
                "traces",
                "first_x",
                "last_x",
                "sky_zero_A",
            ]
        )
        writer.writerows(metadata)
    np.savez_compressed(
        out / "lris.npz",
        wave=np.broadcast_to(GRID, (len(fluxes), len(GRID))),
        flux=fluxes,
        variance=variances,
    )
    return rejected


class RedLine(spectra.Line):
    def __init__(self, dataset, grid, obs, phase, duration, *, narrow=False):
        super().__init__(dataset, grid, obs, CENTRE, 73.0, "default")
        # 900/5500 grating, 1 arcsecond slit. Check deliberately unresolved secondary-core alternative.
        self.phase = phase
        self.duration = duration
        if narrow:
            x, y = self.secondary
            self.secondary = (
                x,
                np.maximum(y, 0.70 * np.exp(-0.5 * ((x - CENTRE) / 1.5) ** 2)),
            )

    def exposure_profile(self, template, gamma, sine, cosine):
        signal = np.zeros_like(self.wave)
        for t in (np.arange(11) + 0.5) / 11 - 0.5:
            phase = 2 * np.pi * (self.phase + t * self.duration / spectra.P)
            signal += self.absorption(
                template, gamma + sine * np.sin(phase) + cosine * np.cos(phase)
            )
        return signal / 11

    def residual_orbit(self, gamma, sine, cosine):
        a = self.exposure_profile(self.primary, gamma, sine, cosine)
        design = np.concatenate((self.base, a[:, :, None]), axis=2)
        coeff = spectra.fit_linear(design, self.obs, self.weight)
        residual = self.obs - np.einsum("ijk,ik->ij", design, coeff)
        return residual, design, coeff


def analyze_red(out, gridpath, narrow=False, midpoint=False, night_zero=False):
    from scipy.optimize import minimize

    rows = list(csv.DictReader((out / "lris-exposures.csv").open()))
    bjd = np.array([float(r["mid_bjd_tdb"]) for r in rows])
    duration = np.array([float(r["duration_s"]) for r in rows])
    ph = spectra.phase(bjd)
    dist = np.minimum(abs(ph - 0.5), np.minimum(ph, 1 - ph))
    # Keep the entire open-shutter interval outside both eclipses, after retaining trains with at least five peaks.
    use = dist > (0.055 + duration / (2 * spectra.P))
    w, t, g, models = atmosphere.load(gridpath)
    interp = atmosphere.interpolate(t, g, models)
    grid = (w, interp([[16530, 6.76]])[0], interp([[8700, 7.83]])[0])
    data = np.load(out / "lris.npz")
    line = RedLine(
        data,
        grid,
        np.ones(len(ph), bool),
        ph,
        0 * duration if midpoint else duration,
        narrow=narrow,
    )
    initial = np.full(len(ph), 0.0)
    baseline = line.residual_orbit(initial, -spectra.K1, 0)[0]
    line.weight *= abs(baseline * np.sqrt(line.weight)) < 6
    orbit_ids = np.floor((bjd - spectra.T0) * 86400 / spectra.P).astype(int)

    def primary(mask):
        def losses(params):
            res, _, _ = line.residual_orbit(
                np.full(len(ph), params[0]), params[1], params[2]
            )
            return (res[mask] ** 2 * line.weight[mask]).sum(axis=1)

        fit = minimize(
            lambda v: losses(v).sum(),
            [0.0, -610.0, 0.0],
            method="Nelder-Mead",
            options={
                "initial_simplex": [
                    [0, -610, 0],
                    [45, -610, 0],
                    [0, -665, 0],
                    [0, -610, 40],
                ],
                "xatol": 0.04,
            },
        )
        if not fit.success:
            raise ArithmeticError(fit.message)
        return dict(
            gamma=float(fit.x[0]),
            sine=float(-fit.x[1]),
            cosine=float(fit.x[2]),
            amplitude=float(np.hypot(*fit.x[1:])),
            cluster_sd=spectra.clustered_error(losses, fit.x, orbit_ids[mask]),
        )

    all_primary = primary(np.ones(len(ph), bool))
    clear_primary = primary(use)
    systemic = np.full(len(ph), clear_primary["gamma"] if night_zero else -7.7)
    res, design, coeff = line.residual_orbit(systemic, -spectra.K1, 0.0)
    weighted = np.swapaxes(design * line.weight[:, :, None], 1, 2)
    proj = np.linalg.solve(weighted @ design, weighted)
    cont = coeff[:, 0, None] + coeff[:, 1, None] * line.base[:, :, 1]

    def signal(k):
        a = -cont * line.exposure_profile(line.secondary, systemic + 20.0, k, 0)
        return (a - (design @ (proj @ a[:, :, None]))[:, :, 0])[use]

    ks = np.unique(np.r_[np.arange(0.0, 701.0, 5), 315.247, 331.1])
    z = np.array([signal(k) for k in ks])
    weight = line.weight[use]
    norm = (z * z * weight).sum(axis=2)
    dot = (z * res[use] * weight).sum(axis=2)
    rs = spectra.summarize(ks, dot, norm, 0.046)
    a, b = list(ks).index(305.0), list(ks).index(331.1)
    delta = 0.046**2 * (norm[b] - norm[a]) - 2 * 0.046 * (dot[b] - dot[a])
    clusters = np.floor((bjd[use] - spectra.T0) * 86400 / spectra.P)
    blocks = np.array([delta[clusters == o].sum() for o in np.unique(clusters)])
    rng = np.random.default_rng(651)
    sd = rng.choice(blocks, (2000, len(blocks))).sum(axis=1).std(ddof=1)
    injection = {}
    for mult in (1, 5):
        a2 = mult * 0.046
        cross = (z * z[b] * weight).sum(axis=(1, 2))
        pure = a2 * a2 * (norm.sum(axis=1) - 2 * cross)
        injection[str(mult)] = [
            float(ks[np.argmin(pure)]),
            float(ks[np.argmin(pure - 2 * a2 * dot.sum(axis=1))]),
        ]
    return dict(
        extracted=len(rows),
        used=int(use.sum()),
        used_ids=[r["koaid"] for r, v in zip(rows, use) if v],
        systemic_kms=float(systemic[0]),
        primary_all=all_primary,
        primary_clear=clear_primary,
        primary_kms=clear_primary["amplitude"],
        sky_zero_A=[
            float(v)
            for v in np.percentile([float(r["sky_zero_A"]) for r in rows], [0, 50, 100])
        ],
        gaussian_chi2_per_dof=float(
            (res[use] ** 2 * weight).sum() / ((weight > 0).sum() - 3 * sum(use))
        ),
        template_distance=float(np.sqrt((weight * (0.046 * (z[b] - z[a])) ** 2).sum())),
        chi2_331_minus_305=float(delta.sum()),
        orbit_cluster_sd=float(sd),
        n_orbit_clusters=len(blocks),
        injections=injection,
        velocities_kms=ks.tolist(),
        **rs
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--grid", type=Path, required=True)
    a = p.parse_args()
    bad = reduce_red(a.out)
    runs = {"skipped_traces": bad}
    for key, narrow, mid, night_zero in [
        ("nominal", False, False, False),
        ("narrow_core", True, False, False),
        ("midpoint", False, True, False),
        ("fitted_zero", False, False, True),
    ]:
        runs[key] = analyze_red(a.out, a.grid, narrow, mid, night_zero)
        print(
            key,
            runs[key]["used"],
            runs[key]["primary_kms"],
            runs[key]["template_distance"],
            flush=True,
        )
    (a.out / "red-profiles.json").write_text(json.dumps(runs, indent=2) + "\n")
