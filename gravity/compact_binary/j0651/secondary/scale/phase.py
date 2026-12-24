"""Forward model the MMT all-phase and quadrature stacks at the published optical calibration."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import json
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares
from scipy.signal import fftconvolve
from .. import orbit
from ....strong_fall.moving_shell.stress.spectra import atmosphere
from . import physical, surface
from .joint import OPTICS
from ..quadrature.geometry import LD

DV = 12.0
HALF = 138
SAMPLE = np.arange(3705.0, 5050.0, 0.4)
FINE = np.exp(np.arange(np.log(3670.0), np.log(5105.0), DV / orbit.C_KMS))
CUTS = ((3730.0, 4018.0), (4025.0, 4180.0), (4250.0, 4455.0), (4760.0, 4970.0))


def basis_nodes(axis, values):
    if np.min(values) < axis[0] or np.max(values) > axis[-1]:
        raise ValueError("Surface outside the DA grid")
    j = np.clip(np.searchsorted(axis, values) - 1, 0, len(axis) - 2)
    f = (values - axis[j]) / (axis[j + 1] - axis[j])
    return ((j, 1 - f), (j + 1, f))


def prepare_star(radius, q, order, teff, logg, distorted, beta, secondary=False):
    if distorted:
        d, _, r, grav, normal, area = surface.elements(radius, q, order)
        g = grav * radius**2
    else:
        d, w = surface.quadrature(order)
        r = np.full(len(w), radius)
        normal = d
        area = w * radius**2
        g = np.ones(len(w))
    temp = teff * (g**beta / np.average(g**beta, weights=area)) ** 0.25
    local_g = logg + np.log10(g)
    pos = r[:, None] * d
    if secondary:
        pos = pos * np.array([-1.0, -1.0, 1.0])
        normal = normal * np.array([-1.0, -1.0, 1.0])
    return pos, normal, area, temp, local_g


def quadrature_flux(stars, ts, gs, wavelength, library, inclination, band):
    """Apply the Gemini passband to the disk-integrated surface flux of each star."""
    path = Path(__file__).parent / "data" / f"gmos-{band}.csv"
    curve = np.loadtxt(path, delimiter=",", skiprows=1)
    response = (
        np.interp(wavelength, curve[:, 0], curve[:, 1], left=0, right=0) / wavelength
    )
    nodes = trapezoid(library * response, wavelength, axis=-1)
    intensity = atmosphere.interpolate(ts, gs, nodes)
    inc = np.deg2rad(inclination)
    direction = np.array([0.0, -np.sin(inc), np.cos(inc)])
    flux = []
    for i, (_, normal, area, temp, logg) in enumerate(stars):
        mu = np.maximum(0, normal @ direction)
        u1, u2 = LD[band][i]
        light = (
            area
            * mu
            * (1 - u1 * (1 - mu) - u2 * (1 - np.sqrt(mu)))
            / (1 - u1 / 3 - u2 / 5)
        )
        flux.append(float(light @ intensity(np.c_[temp, logg])))
    return np.array(flux if len(flux) == 2 else [flux[0], 0.0])


def ensemble(
    stars, ts, gs, incl, orbital_sum, phases, weights, quarter, offsets, k1, k2, config
):
    angle = phases * 2 * np.pi
    inc = np.deg2rad(incl)
    n = np.stack(
        (
            np.sin(inc) * np.cos(angle),
            -np.sin(inc) * np.sin(angle),
            np.full(len(phases), np.cos(inc)),
        ),
        axis=1,
    )
    output = [{}, {}]
    logmom = np.zeros(2)
    tmom = np.zeros(2)
    sumw = np.zeros(2)
    for i, (pos, normal, area, temp, lg) in enumerate(stars):
        u1, u2 = ((-0.106, 0.730), (-0.128, 0.898))[i]
        mu = np.maximum(0, normal @ n.T)
        light = (
            area[:, None]
            * mu
            * (1 - u1 * (1 - mu) - u2 * (1 - np.sqrt(mu)))
            / (1 - u1 / 3 - u2 / 5)
        )
        displacement = np.array([1.0 if i == 0 else -1.0, 0.0, 0.0]) - pos
        front = displacement @ n.T
        perp = np.sum(displacement**2, axis=1)[:, None] - front**2
        light[(front > 0) & (perp < config["radii"][1 - i] ** 2)] = 0
        light *= weights[None, :]
        if i == 1:
            light *= config.get("secondary_gain", 1.0)
        vrot = (orbital_sum / np.sin(inc)) * (
            pos[:, 1, None] * n[:, 0] - pos[:, 0, None] * n[:, 1]
        )
        v = ((-k1 if i == 0 else k2) * np.sin(angle) - offsets)[None, :] + config.get(
            "rotation", 1.0
        ) * vrot
        vpos = v / DV + HALF
        jv = np.floor(vpos).astype(int)
        fv = vpos - jv
        if min(jv.flat) < 0 or max(jv.flat) + 1 > 2 * HALF:
            raise ValueError("Velocity kernel truncated")
        for b, subset in enumerate((np.ones(len(quarter), bool), quarter)):
            l = light[:, subset]
            area_sum = l.sum(axis=1)
            if i == 0:
                logmom[b] = area_sum @ lg
                tmom[b] = area_sum @ temp
                sumw[b] = sum(area_sum)
            for it, wt in basis_nodes(ts, temp):
                for ig, wg in basis_nodes(gs, lg):
                    node = it * len(gs) + ig
                    for code in np.unique(node):
                        patch = node == code
                        weight = l[patch] * (wt[patch] * wg[patch])[:, None]
                        ids = jv[patch][:, subset].ravel()
                        frac = fv[patch][:, subset].ravel()
                        ww = weight.ravel()
                        h = np.bincount(
                            ids, ww * (1 - frac), minlength=2 * HALF + 1
                        ) + np.bincount(ids + 1, ww * frac, minlength=2 * HALF + 1)
                        bucket = output[b]
                        bucket[code] = bucket.get(code, 0) + h
    return output, logmom / sumw, tmom / sumw


def gaussian(x):
    return gaussian_filter1d(x, 2.1 / (2.35482 * 0.4), mode="nearest")


def fit_profile(y, w, ts, gs, flux):
    atm = atmosphere.interpolate(ts, gs, flux)
    masks = [(SAMPLE >= a) & (SAMPLE <= b) for a, b in CUTS]

    def model(params):
        t, g, rv = params
        template = atm((t * 1000, g))
        v = rv / orbit.C_KMS
        return gaussian(np.interp(SAMPLE * (1 - v), w, template) / (SAMPLE / 4500) ** 2)

    def residual(p):
        ref = model(p)
        acc = []
        for use, (lo, hi) in zip(masks, CUTS):
            x = (2 * SAMPLE[use] - hi - lo) / (hi - lo)
            target = y[use] / np.median(y[use])
            a = np.c_[ref[use], ref[use] * x]
            acc.append(a @ np.linalg.lstsq(a, target, rcond=None)[0] - target)
        return np.concatenate(acc)

    # Different sides of the 17,000 K atmosphere grid knot can give local fits.
    solutions = [
        least_squares(
            residual,
            [t0, 6.76, 0.0],
            bounds=([12.0, 6.0, -250.0], [20.0, 7.65, 250.0]),
            x_scale=[1.0, 0.1, 30.0],
            ftol=1e-12,
            gtol=1e-12,
            xtol=1e-12,
        )
        for t0 in (15.25, 16.53, 17.15, 18.5)
    ]
    sol = min((s for s in solutions if s.success), key=lambda s: s.fun @ s.fun)
    return dict(
        temperature_K=float(sol.x[0] * 1000),
        logg=float(sol.x[1]),
        gamma_kms=float(sol.x[2]),
        rms_fraction=float(np.sqrt(np.mean(sol.fun**2))),
    )


def run_one(tag, grid, out):
    opts = {
        "nominal": {},
        "weights": {"weighted": True},
        "measured_shifts": {"measured": True},
        "short_shutter": {"seconds": 0.0},
        "single": {"secondary": False},
        "sphere": {"distorted": False},
        "no_rotation": {"rotation": 0.0},
        "fine": {"order": 18, "samples": 15},
        "low_velocity": {"speed": "318.43147"},
        "high_velocity": {"speed": "346.33479"},
        "model_quadrature": {"model_selection": True},
        "dim_companion": {"light_sigma": -1},
        "measured_light": {"light_sigma": 0},
        "bright_companion": {"light_sigma": 1},
        "null": {
            "distorted": False,
            "rotation": 0.0,
            "seconds": 0.0,
            "secondary": False,
        },
    }[tag]
    spec = json.loads((OPTICS / "results/roche-geometry.json").read_text())["trials"][
        opts.get("speed", "331.1")
    ]["optical"]
    r1, r2, inc = spec["theta"][:3]
    k1, k2 = spec["theta"][9], spec["k2"]
    p = orbit.early_clock()[1]
    opts = dict(opts, radii=[r1, r2])
    ng = opts.get("order", 12)
    w, ts, gs, flux = atmosphere.load(grid)
    star1 = prepare_star(
        r1,
        k1 / k2,
        ng,
        16530,
        physical.log_gravity(k2, p, r1, inc),
        opts.get("distorted", True),
        0.36,
    )
    stars = [star1]
    if opts.get("secondary", True):
        stars.append(
            prepare_star(
                r2,
                k2 / k1,
                ng,
                8700,
                physical.log_gravity(k1, p, r2, inc),
                opts.get("distorted", True),
                0.36,
                True,
            )
        )
    measures = json.loads(
        (Path(__file__).parent / "data/mmt-atmosphere.json").read_text()
    )
    band_flux = {
        band: quadrature_flux(stars, ts, gs, w, flux, inc, band) for band in ("g", "r")
    }
    g1, g2 = band_flux["g"]
    gain = 1.0
    if "light_sigma" in opts:
        target = (
            measures["g_secondary_fraction"]
            + opts["light_sigma"] * measures["g_secondary_fraction_sd"]
        )
        gain = (target / (1 - target)) * (g1 / g2)
    opts["secondary_gain"] = gain
    r_primary, r_secondary = band_flux["r"]
    with (Path(__file__).parent / "data/mmt-2012.csv").open() as f:
        t, y, err = np.array(
            [list(map(float, r.values())) for r in csv.DictReader(f)]
        ).T
    fit = json.loads((out / "velocities.json").read_text())["later_90s"]["fit"]
    idx = np.unique(t.astype(int), return_inverse=True)[1]
    mid = (
        (t - int(t[0])) * 86400 / p + np.asarray(fit["phases"])[idx] / (2 * np.pi) + 0.5
    )
    nodes, wt = np.polynomial.legendre.leggauss(opts.get("samples", 9))
    duration = opts.get("seconds", 90.0)
    phases = (mid[:, None] + nodes[None, :] * 0.5 * duration / p).ravel()
    weight = (
        (err**-2 if opts.get("weighted") else np.ones(len(y)))[:, None] * wt[None, :]
    ).ravel()
    v_pred = -k1 * np.sin(mid * 2 * np.pi) * physical.attenuation(duration, p)
    offsets = (y - np.asarray(fit["means"])[idx]) if opts.get("measured") else v_pred
    subset = abs(v_pred if opts.get("model_selection") else y) > 500
    bins, lg, tlocal = ensemble(
        stars,
        ts,
        gs,
        inc,
        k1 + k2,
        phases,
        weight,
        np.repeat(subset, len(wt)),
        np.repeat(offsets, len(wt)),
        k1,
        k2,
        opts,
    )
    fits = []
    for bucket in bins:
        spectrum = np.zeros_like(FINE)
        for index, h in bucket.items():
            it, ig = divmod(index, len(gs))
            s = np.interp(FINE, w, flux[it, ig]) / (FINE / 4500) ** 2
            spectrum += fftconvolve(s, h, mode="same")
        yfit = gaussian(np.interp(SAMPLE, FINE, spectrum))
        fits.append(fit_profile(yfit, w, ts, gs, flux))
    return dict(
        case=tag,
        all=len(t),
        selected=int(subset.sum()),
        radii=[r1, r2],
        secondary_gain=float(gain),
        g_fraction_before=float(g2 / (g1 + g2)),
        g_fraction_after=float(gain * g2 / (g1 + gain * g2)),
        r_fraction_after=float(gain * r_secondary / (r_primary + gain * r_secondary)),
        k1=k1,
        k2=k2,
        fits=fits,
        apparent_logg_shift=fits[1]["logg"] - fits[0]["logg"],
        apparent_temp_shift_K=fits[1]["temperature_K"] - fits[0]["temperature_K"],
        brightness_logg_shift=float(lg[1] - lg[0]),
        brightness_temp_shift_K=float(tlocal[1] - tlocal[0]),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--grid", type=Path, required=True)
    p.add_argument("--workers", type=int, default=3)
    a = p.parse_args()
    with ProcessPoolExecutor(a.workers) as pool:
        result = list(
            pool.map(
                partial(run_one, grid=a.grid, out=a.out),
                (
                    "nominal",
                    "weights",
                    "measured_shifts",
                    "short_shutter",
                    "single",
                    "sphere",
                    "no_rotation",
                    "fine",
                    "low_velocity",
                    "high_velocity",
                    "model_quadrature",
                    "dim_companion",
                    "measured_light",
                    "bright_companion",
                    "null",
                ),
            )
        )
    (a.out / "phase-pressure.json").write_text(json.dumps(result, indent=2) + "\n")
