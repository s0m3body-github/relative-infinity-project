"""Calibrate relative throughput and coadd disjoint detector samples in the white-dwarf rest frame."""

import json

import numpy as np
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
import astropy.units as u
from astropy.utils import iers
from scipy.signal import find_peaks
from scipy.ndimage import gaussian_filter1d
from scipy.special import ndtr

from . import reduce
from simulator.comparison import rows

WAVE = np.arange(3740.0, 5173.0, 0.8)
ARCHIVE_URL = "https://dataportal.eso.org/dataPortal/file/"
FLUX_URL = "https://ftp.eso.org/pub/stecf/standards/ctiostan/f"
STANDARDS = (
    ("eg21", "FORS2.2011-12-20T00:43:19.077"),
    ("ltt3218", "FORS2.2011-12-20T08:36:07.914"),
    ("ltt3218", "FORS2.2011-12-21T08:27:23.638"),
)


def throughput(out):
    result = []
    directory = out / "standards"
    directory.mkdir(exist_ok=True)
    metadata = rows(reduce.PARENT / "raw-frames.csv")
    ids = [
        next(
            r["dp_id"]
            for r in metadata
            if r["exposure_id"] == n and r["detector"] == "Norma III"
        )
        for n in ("1", "17")
    ]
    cal = reduce.associations(out, set(ids))
    for k, (star, identifier) in enumerate(STANDARDS):
        path = directory / identifier
        reduce.download(ARCHIVE_URL + identifier, path)
        tab = directory / ("ctiostan-" + star)
        if not tab.exists():
            from urllib.request import urlopen

            with urlopen(FLUX_URL + star + ".dat", timeout=30) as f:
                tab.write_bytes(f.read())
        wl, flux, _, bins = np.loadtxt(tab, unpack=True)
        cs = cal[ids[int(k == 2)]]
        bias = tuple(sorted(cs["BIAS"]))
        flat = tuple(sorted(cs["SCREEN_FLAT_LSS"]))
        with reduce.read_image(path) as hd:
            im = (hd[0].data - reduce.master_bias(bias)) / reduce.master_flat(
                flat, bias
            )
        centre = int(np.nanargmax(np.nanmedian(im[55:136, 850:1100], axis=1)) + 55)
        tr, _ = reduce.trace(im, centre)
        counts, variance = reduce.extract(im, tr, 0.53, 3.2, 9)
        arc = reduce.read_image(cs["LAMP_LSS"][0])[0].data
        cat = reduce.read_image(cs["MASTER_LINECAT"][0])[1].data["WLEN"]
        w, _ = reduce.arc_solution(arc, tr, cat)
        # These standards use a displaced MOS aperture. Register its six stellar
        # Balmer lines before comparing against the published 50-A flux bins.
        sm = gaussian_filter1d(counts, 3) / gaussian_filter1d(counts, 85)
        minima, _ = find_peaks(-sm, prominence=0.05, distance=18)
        balmer = np.array([3835.39, 3889.05, 3970.07, 4101.74, 4340.47, 4861.33])
        observed = np.array(
            [w[min(minima, key=lambda i: abs(w[i] - (line - 63)))] for line in balmer]
        )
        offset = np.polynomial.Polynomial.fit(observed, balmer - observed, 2)
        rms = np.sqrt(np.mean((observed + offset(observed) - balmer) ** 2))
        if rms > 1.5 or np.max(abs(offset(observed))) > 85:
            raise ValueError("Check MOS slit registration on the flux standard")
        w = w + offset(w)
        x = []
        y = []
        for centre, strong, span in zip(wl, flux, bins):
            mask = (abs(w - centre) <= span / 2) & np.isfinite(variance)
            if (
                mask.sum() < 55
                or centre - span / 2 < w[0]
                or centre + span / 2 > w[-1]
                or centre < 3780
                or centre > 5200
            ):
                continue
            x.append(centre)
            y.append(np.log(np.nanmean(counts[mask] / np.gradient(w)[mask]) / strong))
        x = np.array(x)
        y = np.array(y)
        smooth = np.polynomial.Polynomial.fit(x, y, 4)
        response = np.exp(smooth(WAVE) - smooth(4400))
        result.append(response)
    return np.array(result)


def barycentric_corrections():
    iers.conf.auto_download = False
    frames = [
        r
        for r in rows(reduce.PARENT / "raw-frames.csv")
        if r["detector"] == "Norma III"
    ]
    tt = Time(
        [
            float(r["mjd_start_utc"]) + float(r["duration_s"]) / 2 / 86400
            for r in frames
        ],
        format="mjd",
        scale="utc",
        location=EarthLocation.from_geodetic(
            -70.404 * u.deg, -24.627 * u.deg, 2635 * u.m
        ),
    )
    return (
        SkyCoord(57.1818 * u.deg, 4.5366 * u.deg)
        .radial_velocity_correction(obstime=tt)
        .to_value(u.km / u.s)
    )


def make_bins(wave, flux, var):
    index = np.floor((wave - WAVE[0]) / 0.8 + 0.5).astype(int)
    ok = (
        np.isfinite(flux)
        & np.isfinite(var)
        & (var > 0)
        & (index >= 0)
        & (index < len(WAVE))
    )
    idx = index[ok]
    weight = np.bincount(idx, weights=1 / var[ok], minlength=len(WAVE))
    counts = np.bincount(idx, weights=flux[ok] / var[ok], minlength=len(WAVE))
    return (
        np.divide(counts, weight, out=np.full_like(counts, np.nan), where=weight > 0),
        weight,
    )


def combine(
    out, sample="selected", aperture=5, calibration="both", omit=None, kernels=False
):
    table = rows(reduce.PARENT / "velocities.csv")
    data = np.load(out / "extracted.npz")
    with np.load(out / "controls.npz") as aux:
        berv = aux["berv"]
        responses = aux["response"]
    meta = json.loads((out / "extraction.json").read_text())
    indices = {
        "selected": [k for k in range(8, 34) if k != 14],
        "all": list(range(34)),
        "night1": [k for k in range(8, 16) if k != 14],
        "night2": list(range(16, 34)),
        "rotated": list(range(8)),
    }
    picks = [i for i in indices[sample] if i + 1 != omit]
    values = []
    weights = []
    for i in picks:
        r = table[i]
        wave = data["wd_wave"][i]
        velocity = float(r["wd"]) - berv[i]
        rest = wave * np.sqrt((1 - velocity / reduce.C) / (1 + velocity / reduce.C))
        cal = {
            "both": np.sqrt(responses[0] * responses[1]) if i < 16 else responses[2],
            "eg21": responses[0],
            "ltt": responses[1 if i < 16 else 2],
            "raw": np.ones_like(WAVE),
        }[calibration]
        scale = np.gradient(wave) * np.interp(wave, WAVE, cal)
        val, wt = make_bins(
            rest,
            data[f"wd_flux{aperture}"][i] / scale,
            data[f"wd_var{aperture}"][i] / scale**2,
        )
        norm = np.nanmedian(val[(WAVE > 4400) & (WAVE < 4700)])
        values.append(val / norm)
        weights.append(wt * norm**2)
    values = np.asarray(values)
    weights = np.asarray(weights)
    template = np.nanmedian(values, axis=0)
    # Relative chromatic slit loss and exposure differences. Compare to the median stellar
    # spectrum in broad bins. This removes no common absorption feature across exposures.
    for i in range(len(picks)):
        means = []
        centres = []
        for ix in np.array_split(np.arange(len(WAVE)), 18):
            ratio = values[i, ix] / template[ix]
            valid = np.isfinite(ratio) & (weights[i, ix] > 0) & (template[ix] > 0.15)
            if valid.sum() > 15:
                means.append(np.median(ratio[valid]))
                centres.append(np.mean(WAVE[ix]))
        factor = np.polynomial.Polynomial.fit(centres, means, 3)(WAVE)
        factor = np.maximum(0.2, factor)
        values[i] /= factor
        weights[i] *= factor**2
    template = np.nanmedian(values, axis=0)
    residual = (values - template) * np.sqrt(weights)
    reject = np.abs(residual) > 5
    weights = np.where(reject | ~np.isfinite(values), 0, weights)
    total = weights.sum(axis=0)
    flux = np.divide(
        np.nansum(values * weights, axis=0),
        total,
        out=np.zeros_like(total),
        where=total > 0,
    )
    error = np.sqrt(
        np.divide(1, total, out=np.full_like(total, np.inf), where=total > 0)
    )
    chi = np.sum(
        np.where(weights > 0, (np.nan_to_num(values) - flux) ** 2 * weights, 0)
    )
    dof = int(np.sum(weights > 0) - np.count_nonzero(total))
    # Estimate, on seven wavelength slices, the weighted second moment of finite exposure
    # orbital smearing, truncated cross-slit seeing, and the arc-constrained optical profile.
    anchors = np.linspace(WAVE[0], WAVE[-1], 7)
    sig2 = np.zeros((len(picks), len(anchors)))
    dv_grid = np.arange(-400.0, 401.0, 10.0)
    all_kernels = []
    for k, i in enumerate(picks):
        r = table[i]
        z = meta[i]["wd"]
        wave = data["wd_wave"][i]
        seeing_sigma = data["wd_sigma"][i] * reduce.SCALE
        seeing = np.interp(anchors, wave, seeing_sigma)
        limit = 0.5 / seeing
        var_trunc = seeing**2 * (
            1
            - 2
            * limit
            * np.exp(-(limit**2) / 2)
            / (np.sqrt(2 * np.pi) * (2 * ndtr(limit) - 1))
        )
        pix = np.interp(anchors, wave, np.gradient(wave))
        sig2_inst = pix**2 * (
            z["optical_sigma_pix"] ** 2 + z["slit_width_pix"] ** 2 * var_trunc
        )
        # The input arc fit includes pixel integration. Nearest-bin coaddition has an
        # additional finite spread of detector centres across each 0.8-A rest bin.
        phase = float(r["phase"])
        u = np.linspace(-0.5, 0.5, 101)
        span = float(r["exposure_s"]) / (0.102424061371 * 86400)
        dv = -351 * np.cos(2 * np.pi * (phase + u * span))
        sig2[k] = sig2_inst + (np.std(dv) * anchors / reduce.C) ** 2 + 0.8**2 / 12
        if kernels:
            # Resolve each finite-exposure velocity distribution and the illumination of
            # its slit. Deposit into two surrounding velocity bins to retain centroids.
            def discrete(v, weights):
                ix = (v - dv_grid[0]) / 10.0
                left = np.floor(ix).astype(int)
                frac = ix - left
                k = np.zeros(len(dv_grid))
                np.add.at(k, left, weights * (1 - frac))
                np.add.at(k, left + 1, weights * frac)
                return k / k.sum()

            times = (np.arange(100) + 0.5) / 100 - 0.5
            sampled = -351 * np.cos(2 * np.pi * (phase + times * span))
            orbit = discrete(sampled - sampled.mean(), np.ones(len(times)))
            shape = []
            for a, h, disp in zip(anchors, seeing, pix):
                yy = (np.arange(61) + 0.5) / 61 - 0.5
                slit = discrete(
                    yy * z["slit_width_pix"] * disp * reduce.C / a,
                    np.exp(-0.5 * (yy / h) ** 2),
                )
                binning = discrete(yy * 0.8 * reduce.C / a, np.ones(len(yy)))
                k0 = np.convolve(
                    np.convolve(orbit, slit, mode="same"), binning, mode="same"
                )
                k0 = gaussian_filter1d(
                    k0, z["optical_sigma_pix"] * disp * reduce.C / (a * 10)
                )
                shape.append(k0 / k0.sum())
            all_kernels.append(shape)
    localwt = np.array(
        [[np.median(w[np.abs(WAVE - a) < 45]) for a in anchors] for w in weights]
    )
    sigma = np.sqrt((sig2 * localwt).sum(axis=0) / localwt.sum(axis=0))
    if kernels:
        sigma = (np.array(all_kernels) * localwt[:, :, None]).sum(axis=0) / localwt.sum(
            axis=0
        )[:, None]
    return (
        flux,
        error,
        sigma,
        {
            "exposures": len(picks),
            "rejected": int(reject.sum()),
            "exposure_dof": dof,
            "exposure_chi2_per_dof": float(chi / dof),
        },
    )
