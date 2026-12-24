"""Fit the ten Sloan shutters with two diluted, Doppler-broadened white-dwarf spectra."""

import argparse
import csv
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares
from scipy.signal import fftconvolve

from .. import orbit, reduce
from ..quadrature import geometry
from ....strong_fall.moving_shell.stress.spectra import atmosphere, openwd

P = orbit.early_clock()[1]
C = orbit.C_KMS
DV = 16.0
WINDOWS = (
    (3792.0, 4020.0),
    (4025.0, 4180.0),
    (4250.0, 4455.0),
    (4760.0, 4970.0),
    (6450.0, 6680.0),
)
CENTRES = (3835.39, 3889.05, 3970.07, 4101.73, 4340.47, 4861.33, 6562.80)
SITE = EarthLocation.from_geodetic(-105.820278 * u.deg, 32.78028 * u.deg, 2788 * u.m)
R1, R2, INC = 0.218, 0.0835, 85.5
LINES = ("higher", "delta", "gamma", "beta", "alpha")


def motion_kernel(v, weights):
    z = v / DV + 62
    j = np.floor(z).astype(int)
    frac = z - j
    return np.bincount(j, weights * (1 - frac), minlength=125) + np.bincount(
        j + 1, weights * frac, minlength=125
    )


def rotation(velocity):
    if velocity <= 0:
        return np.ones(1)
    u = np.arange(-int(velocity / DV), int(velocity / DV) + 1) * DV / velocity
    eps = 0.36
    kernel = 2 * (1 - eps) * np.sqrt(np.maximum(0, 1 - u * u)) + 0.5 * np.pi * eps * (
        1 - u * u
    )
    return kernel / kernel.sum()


class Shutters:
    def __init__(self, path):
        iers.conf.auto_download = False
        self.data = []
        self.info = []
        with fits.open(path) as hd:
            for k, blue in enumerate(hd[4:14]):
                red = hd[14 + k]
                h = blue.header
                if (
                    blue.name[3:] != red.name[3:]
                    or h["TAI-BEG"] != red.header["TAI-BEG"]
                ):
                    raise ValueError("Unpaired exposures")
                self.info.append(
                    dict(
                        id=blue.name[3:11],
                        night=h["MJD"],
                        start_tai_seconds=h["TAI-BEG"],
                        duration=h["EXPTIME"],
                        elapsed=h["TAI-END"] - h["TAI-BEG"],
                    )
                )
                rec = []
                for j, (lo, hi) in enumerate(WINDOWS):
                    tab = (blue if j < 4 else red).data
                    wave = openwd.air(10.0 ** np.asarray(tab["loglam"], float))
                    keep = (
                        (wave >= lo)
                        & (wave <= hi)
                        & (tab["ivar"] > 0)
                        & np.isfinite(tab["flux"])
                        & (abs(wave - 3933.66) > 3.5)
                    )
                    x = wave[keep]
                    sd = 1 / np.sqrt(tab["ivar"][keep].astype(float))
                    counts = tab["flux"][keep].astype(float)
                    rec.append(
                        (
                            x,
                            counts,
                            sd,
                            np.array(tab["mask"][keep]),
                            float(
                                np.median(tab["wdisp"][keep]) * C * np.log(10) * 1e-4
                            ),
                        )
                    )
                self.data.append(rec)
        mid = (
            Time(
                [r["start_tai_seconds"] / 86400 for r in self.info],
                format="mjd",
                scale="tai",
                location=SITE,
            )
            + [r["duration"] / 2 for r in self.info] * u.s
        )
        times = (mid.tdb + mid.light_travel_time(reduce.STAR)).jd
        self.times = (times - times[0]) * 86400 / P
        for row, t in zip(self.info, times):
            row["mid_bjd_tdb"] = float(t)


class Model:
    def __init__(self, shutters, gridpath, case):
        self.sh = shutters
        self.case = case
        self.k2 = case.get("k2", 331.1)
        self.k1 = case.get("k1", 615.05)
        self.ratio = case.get("area", (R2 / R1) ** 2)
        self.degree = case.get("degree", 1)
        self.t_grid = atmosphere.load(gridpath)
        w, t, g, models = openwd.grid(gridpath) if case.get("openwd") else self.t_grid
        self.bounds = (
            [12.1, max(5.75, g[0]), -250.0, -0.52],
            [21.5, min(7.7, g[-1]), 250.0, 1.52],
        )
        # The Warwick cores in this release fall near vacuum wavelengths. Keep its published coordinate as a control.
        self.primary_wave = (
            w if case.get("openwd") or case.get("tabulated") else openwd.air(w)
        )
        self.primary = atmosphere.interpolate(t, g, models)
        w2, t2, g2, s2 = self.t_grid
        sec = atmosphere.interpolate(t2, g2, s2)((8700, 7.83))
        # Integrating a linear limb-darkened rotation kernel assumes a rigid sphere.
        rot = case.get("rotation", 1.0)
        shape_k2 = case.get("shape_k2", self.k2)
        self.rot1 = rotation(rot * R1 * (self.k1 + shape_k2))
        self.rot2 = rotation(rot * R2 * (self.k1 + shape_k2))
        self.segment = []
        for lo, hi in WINDOWS:
            fine = np.exp(np.arange(np.log(lo) - 0.006, np.log(hi) + 0.006, DV / C))
            secfine = np.interp(fine, openwd.air(w2), sec) / (fine / 4500) ** 2
            self.segment.append((fine, fftconvolve(secfine, self.rot2, mode="same")))
        self.pixels = []
        for k, rec in enumerate(shutters.data):
            groups = []
            for j, (x, counts, sd, mask, sigma) in enumerate(rec):
                use = np.ones(len(x), bool)
                if case.get("strict_mask"):
                    use &= mask == 0
                if case.get("core_cut"):
                    for centre in CENTRES:
                        use &= abs(x - centre) >= case["core_cut"]
                lo, hi = WINDOWS[j]
                basis = np.polynomial.legendre.legvander(
                    (2 * x[use] - lo - hi) / (hi - lo), self.degree
                )
                groups.append(
                    (x[use], counts[use], sd[use], basis, sigma * case.get("lsf", 1.0))
                )
            self.pixels.append(groups)
        self.light = {}
        for b in ("g", "r"):
            curves = geometry.templates(
                R1, R2, INC, self.k1 / shape_k2, b, "roche", 512, "sparse", 0.36
            )
            self.light[b] = [v[0] for v in curves]

    @lru_cache(maxsize=24)
    def blurred_primary(self, t, g):
        f = self.primary((t * 1000, g))
        out = []
        for w, _ in self.segment:
            primary = np.interp(w, self.primary_wave, f) / (w / 4500) ** 2
            out.append(fftconvolve(primary, self.rot1, mode="same"))
        return out

    @lru_cache(maxsize=256)
    def kernels(self, k, band, phase):
        r = self.sh.info[k]
        n = self.case.get("samples", 96)
        time = (np.arange(n) + 0.5) / n - 0.5
        arg = phase + self.sh.times[k] + time * r["duration"] / P
        gap = r["elapsed"] - r["duration"]
        # Envelope the unlocated 468 s pause in shutter 44124, plus normal read overheads.
        placement = self.case.get("placement", "start")
        if placement == "end":
            arg += gap / P
        if placement == "split":
            arg += (time > 0) * gap / P
        if self.case.get("full_cycle"):
            arg = (np.arange(n) + 0.5) / n
        sin = np.sin(2 * np.pi * arg)
        light = [
            np.interp(arg % 1, np.linspace(0, 1, len(curve)), curve)
            for curve in self.light[band]
        ]
        if self.case.get("no_orbital"):
            sin = np.zeros(n)
        if self.case.get("stationary"):
            sin = np.zeros(n)
            light = np.ones((2, n))
        return (
            motion_kernel(-self.k1 * sin, light[0] / n),
            motion_kernel(self.k2 * sin, light[1] / n),
        )

    def residuals(self, par, groups, keep, details=False, wing_calibration=False):
        t, g, gamma, phase = par
        primary = self.blurred_primary(float(t), float(g))
        result = []
        doppler = np.sqrt((1 - gamma / C) / (1 + gamma / C))
        for k in keep:
            for j in groups:
                x, y, sd, basis, sigma = self.pixels[k][j]
                w, secondary = self.segment[j]
                m1, m2 = self.kernels(k, "g" if j < 4 else "r", float(phase))
                model = fftconvolve(
                    primary[j], m1, mode="same"
                ) + self.ratio * fftconvolve(secondary, m2, mode="same")
                line = np.interp(x * doppler, w, gaussian_filter1d(model, sigma / DV))
                design = basis * (line / sd)[:, None]
                wings = (
                    abs(x - 6562.80) > 75
                    if wing_calibration and j == 4
                    else slice(None)
                )
                a = np.linalg.lstsq(design[wings], (y / sd)[wings], rcond=None)[0]
                pred = sd * (design @ a)
                res = (pred - y) / sd
                result.append((k, j, x, y, sd, pred) if details else res)
        return result if details else np.concatenate(result)

    def fit(self, groups, keep, start=None):
        guesses = (0.05, 0.30, 0.55, 0.80) if start is None else (start[3],)
        candidates = []
        for ph in guesses:
            init = [16.4, 6.8, 0.0, ph] if start is None else start

            def residual(v):
                return self.residuals(v, groups, keep)

            fixed = (
                self.case.get("stationary")
                or self.case.get("full_cycle")
                or "fixed_phase" in self.case
            )
            phase_value = self.case.get("fixed_phase", 0.0)
            n = 3 if fixed else 4
            sol = least_squares(
                lambda v: residual(np.r_[v, phase_value] if fixed else v),
                np.array(init)[:n],
                bounds=tuple(q[:n] for q in self.bounds),
                x_scale=[1.0, 0.15, 30.0, 0.08][:n],
                diff_step=None,
                ftol=1e-8,
                max_nfev=70,
            )
            if not sol.success:
                continue
            cov = np.linalg.pinv(sol.jac.T @ sol.jac)
            p = np.r_[sol.x, phase_value] if fixed else sol.x
            dof = (
                len(sol.fun) - len(groups) * len(keep) * (self.degree + 1) - len(sol.x)
            )
            chi = float(sol.fun @ sol.fun)
            cov *= max(1.0, chi / dof)
            candidates.append(
                dict(
                    params=p.tolist(),
                    chi2=chi,
                    dof=dof,
                    errors=np.sqrt(np.diag(cov)).tolist(),
                    covariance=cov.tolist(),
                    n_pixels=len(sol.fun),
                    active=sol.active_mask.tolist(),
                )
            )
            if fixed:
                break
        if not candidates:
            raise RuntimeError("No converged spectral fit")
        return min(candidates, key=lambda r: r["chi2"])


def run(shutters, grid, out, mode):
    cases = {
        "nominal": {},
        "static_orbit": {"no_orbital": True},
        "stationary_single": {"stationary": True, "area": 0.0, "rotation": 0.0},
        "full_cycle": {"full_cycle": True},
        "single": {"area": 0.0},
        "curved": {"degree": 2},
        "no_rotation": {"rotation": 0.0},
        "no_core": {"core_cut": 3.0},
        "openwd": {"openwd": True},
        "tabulated": {"tabulated": True},
        "end": {"placement": "end"},
        "split": {"placement": "split"},
        "fine": {"samples": 192},
        "strict_mask": {"strict_mask": True},
        "short_speed": {"k2": 312.0},
        "long_speed": {"k2": 350.0},
        "exclude_interrupt": {},
    }
    if mode == "static_same_phase":
        nominal = json.loads((out / "sloan-nominal.json").read_text())["fit"]
        cases[mode] = {"no_orbital": True, "fixed_phase": nominal["params"][3]}
    sh = Shutters(shutters)
    m = Model(sh, grid, cases[mode])
    include = [
        k
        for k in range(10)
        if mode != "exclude_interrupt" or sh.info[k]["id"] != "00044124"
    ]
    groups = [0, 1, 2, 3]
    fit = m.fit(groups, include)
    held = m.residuals(fit["params"], [4], include)
    result = dict(
        configuration=cases[mode],
        fit=fit,
        shutters=sh.info,
        held_alpha_chi2=float(held @ held),
        held_alpha_pixels=len(held),
        fitted_exposures=include,
    )
    if mode == "nominal":
        extra = {}
        for day in sorted({s["night"] for s in sh.info}):
            for tag, kk in [
                ("night", [k for k in include if sh.info[k]["night"] == day]),
                ("delete", [k for k in include if sh.info[k]["night"] != day]),
            ]:
                extra[f"{tag}-{day}"] = m.fit(groups, kk)
        result["subsets"] = extra
        result["all_lines"] = m.fit([*groups, 4], include)
        result["alpha_only"] = m.fit([4], include)
        with (out / "sloan-line-pixels.csv").open("w", newline="") as stream:
            wr = csv.writer(stream, lineterminator="\n")
            wr.writerow(["exposure", "line", "wave_air_A", "flux", "sd", "fitted_flux"])
            for k, j, x, y, sd, pred in m.residuals(
                fit["params"], [*groups, 4], include, True
            ):
                wr.writerows(
                    zip(
                        [sh.info[k]["id"]] * len(x), [LINES[j]] * len(x), x, y, sd, pred
                    )
                )
    (out / ("sloan-" + mode + ".json")).write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fits", type=Path, required=True)
    p.add_argument("--grid", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--case", default="nominal")
    a = p.parse_args()
    run(a.fits, a.grid, a.out, a.case)
