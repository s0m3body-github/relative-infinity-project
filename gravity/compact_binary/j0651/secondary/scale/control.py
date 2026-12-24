"""Check pressure-derived speeds on CSS 41177 using two spectra and its measured secondary velocity."""

import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares
from scipy.signal import fftconvolve

from ....strong_fall.moving_shell.stress.spectra import atmosphere, openwd
from . import physical, sloan
from .archive import HERE, rows

INPUT = json.loads((HERE / "data/css-atmosphere.json").read_text())
ARCHIVE = "https://astrosparcl.datalab.noirlab.edu/api/"
PLATES = {"SDSS-DR17": (2343, 53735, 216), "BOSS-DR17": (6459, 56273, 112)}


def post(endpoint, payload):
    req = Request(
        ARCHIVE + endpoint,
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
    )
    with urlopen(req, timeout=60) as response:
        return json.load(response)


def fetch(out):
    ra, dec = INPUT["ra_deg"], INPUT["dec_deg"]
    targets = post(
        "find/?limit=50",
        dict(
            outfields=["sparcl_id", "specid", "ra", "dec", "data_release"],
            search=[
                ["ra", ra - 0.0008, ra + 0.0008],
                ["dec", dec - 0.0008, dec + 0.0008],
            ],
        ),
    )[1:]
    found = set()
    with (out / "css-spectra.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["release", "wave_vac_A", "flux", "ivar", "wdisp_pix"])
        for t in sorted(targets, key=lambda t: t["data_release"]):
            release = t["data_release"]
            if release not in PLATES:
                continue
            if release in found:
                raise ValueError("Ambiguous plate for CSS 41177")
            fields = "sparcl_id,specid,data_release,flux,ivar,wavelength,wave_sigma,plate,fiberid,mjd"
            query = urlencode(dict(include=fields, format="json", dataset_list=release))
            spec = post("spectras/?" + query, [t["sparcl_id"]])[1]
            if tuple(spec[k] for k in ("plate", "mjd", "fiberid")) != PLATES[release]:
                raise ValueError("CSS plate identity")
            found.add(release)
            for record in zip(
                *(spec[k] for k in ("wavelength", "flux", "ivar", "wave_sigma")),
                strict=True
            ):
                writer.writerow([release, *record])
    if found != set(PLATES):
        raise ValueError("Missing CSS spectrum")


class Coadd:
    def __init__(self, src, grid, setup, releases):
        v = INPUT
        self.r1 = v["primary_radius_solar"] / v["separation_solar"]
        self.r2 = v["secondary_radius_solar"] / v["separation_solar"]
        if setup == "small_radius":
            self.r1 = (v["primary_radius_solar"] - v["primary_radius_sd_solar"]) / (
                v["separation_solar"] + v["separation_sd_solar"]
            )
        if setup == "large_radius":
            self.r1 = (v["primary_radius_solar"] + v["primary_radius_sd_solar"]) / (
                v["separation_solar"] - v["separation_sd_solar"]
            )
        self.p = v["period_days"] * 86400
        self.i = v["inclination_deg"]
        self.k1 = v["primary_kms"]
        if setup.startswith("openwd"):
            self.w, ts, gs, library = openwd.grid(grid, max_logg=8.0)
        else:
            w, ts, gs, library = atmosphere.load(grid)
            self.w = openwd.air(w)
        self.hst = setup.endswith("hst")
        self.atm = atmosphere.interpolate(ts, gs, library)
        t2 = {"cool": 10436.0, "warm": 11678.0}.get(setup, v["temperature2_K"])
        self.secondary = self.atm(
            (t2, physical.log_gravity(self.k1, self.p, self.r2, self.i))
        )
        self.ratio = 0.0 if setup == "single" else (self.r2 / self.r1) ** 2
        n = 128
        phase = (np.arange(n) + 0.5) / n
        angle = 2 * np.pi * phase
        self.sine = np.sin(angle)
        if setup == "static":
            self.sine = np.zeros(n)
        if setup == "quadratures":
            self.sine = np.sign(self.sine)
        if setup == "receding_primary":
            self.sine = np.full(n, -1.0)
        self.weight = np.ones((2, n)) / n
        # The round-disk occultation bounds the relative contribution near conjunction.
        if setup not in ("receding_primary", "quadratures"):
            separation = np.sqrt(
                np.sin(angle) ** 2 + (np.cos(angle) * np.cos(np.deg2rad(self.i))) ** 2
            )
            for j, d in enumerate(separation):
                a, b = self.r1, self.r2
                if d >= a + b:
                    continue
                if d <= abs(a - b):
                    area = np.pi * min(a, b) ** 2
                else:
                    area = (
                        a * a * np.arccos((d * d + a * a - b * b) / (2 * d * a))
                        + b * b * np.arccos((d * d + b * b - a * a) / (2 * d * b))
                        - 0.5
                        * np.sqrt(
                            (-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b)
                        )
                    )
                i = int(np.cos(angle[j]) < 0)
                self.weight[i, j] *= 1 - area / (np.pi * (a, b)[i] ** 2)
        self.spectra = {}
        for plate in releases:
            records = np.array(
                [
                    [float(r[k]) for k in ("wave_vac_A", "flux", "ivar", "wdisp_pix")]
                    for r in src
                    if r["release"] == plate
                ]
            )
            wave, y, ivar, width = records.T
            x = openwd.air(wave)
            windows = []
            for lo, hi in sloan.WINDOWS:
                keep = (
                    (x >= lo)
                    & (x <= hi)
                    & (abs(x - 3933.66) > 3.5)
                    & (ivar > 0)
                    & (width > 0)
                )
                fine = np.exp(
                    np.arange(
                        np.log(lo) - 0.006, np.log(hi) + 0.006, sloan.DV / sloan.C
                    )
                )
                leg = np.polynomial.legendre.legvander(
                    (2 * x[keep] - lo - hi) / (hi - lo), 2 if setup == "curved" else 1
                )
                windows.append(
                    (
                        fine,
                        np.interp(fine, self.w, self.secondary) / (fine / 4500) ** 2,
                        x[keep],
                        y[keep],
                        np.sqrt(ivar[keep]),
                        leg,
                        np.median(width[keep]) * sloan.C * np.log(10) * 1e-4,
                    )
                )
            self.spectra[plate] = windows

    def residual(self, params, use_alpha=False, only_alpha=False):
        t, k2, *zeros = params
        g = physical.log_gravity(k2, self.p, self.r1, self.i)
        raw = self.atm((t * 1000, g))
        # Rigid synchronous projected rotation and the unknown within-stack phase distribution.
        rot1 = sloan.rotation(self.r1 * (self.k1 + k2))
        rot2 = sloan.rotation(self.r2 * (self.k1 + k2))
        h1 = fftconvolve(
            sloan.motion_kernel(-self.k1 * self.sine, self.weight[0]), rot1
        )
        h2 = fftconvolve(sloan.motion_kernel(k2 * self.sine, self.weight[1]), rot2)
        result = []
        for windows, zero in zip(self.spectra.values(), zeros, strict=True):
            for j, (fine, sec, x, y, inv, basis, sigma) in enumerate(windows):
                if (only_alpha and j != 4) or (not use_alpha and j == 4):
                    continue
                a = np.interp(fine, self.w, raw) / (fine / 4500) ** 2
                spec = fftconvolve(a, h1, mode="same") + self.ratio * fftconvolve(
                    sec, h2, mode="same"
                )
                model = np.interp(
                    x / (1 + zero / sloan.C),
                    fine,
                    gaussian_filter1d(spec, sigma / sloan.DV),
                )
                design = basis * (model * inv)[:, None]
                residual = (
                    design @ np.linalg.lstsq(design, y * inv, rcond=None)[0] - y * inv
                )
                result.append(residual)
        return np.concatenate(result)

    def fit(self, k=None):
        n = len(self.spectra)
        fixed = k is not None

        def extend(p):
            return np.r_[p[0], k, p[1:]] if fixed else p

        lo = [14.0] + ([] if fixed else [60.0]) + [-650.0] * n
        hi = [24.999] + ([] if fixed else [600.0]) + [650.0] * n
        starts = [
            [tt] + ([] if fixed else [kk]) + [130.0] * n
            for tt, kk in [(18.5, 160.0), (22.0, 280.0), (24.0, 400.0)]
        ]

        def residual(p):
            flux = self.residual(extend(p))
            if self.hst:
                error = np.hypot(
                    INPUT["hst_statistical_sd_K"], INPUT["hst_systematic_sd_K"]
                )
                return np.r_[
                    flux, (p[0] * 1000 - INPUT["hst_primary_temperature_K"]) / error
                ]
            return flux

        solves = [
            least_squares(
                residual,
                p,
                bounds=(lo, hi),
                x_scale=[1.0] + ([] if fixed else [30.0]) + [30.0] * n,
            )
            for p in starts
        ]
        sol = min((s for s in solves if s.success), key=lambda s: s.fun @ s.fun)
        pars = extend(sol.x)
        chi = float(sol.fun @ sol.fun)
        dof = (
            len(sol.fun)
            - len(sol.x)
            - sum(
                sum(w[5].shape[1] for w in lines[:4]) for lines in self.spectra.values()
            )
        )
        held = self.residual(pars, True, True)
        cov = np.linalg.pinv(sol.jac.T @ sol.jac) * max(1.0, chi / dof)
        return dict(
            temp_K=pars[0] * 1000,
            temp_conditional_sd_K=1000 * float(np.sqrt(cov[0, 0])),
            k2=float(pars[1]),
            logg=physical.log_gravity(pars[1], self.p, self.r1, self.i),
            k2_conditional_sd=None if fixed else float(np.sqrt(cov[1, 1])),
            zero_kms=pars[2:].tolist(),
            chi2=chi,
            dof=dof,
            fit_pixels=len(sol.fun) - int(self.hst),
            held_alpha_chi2=float(held @ held),
            held_alpha_pixels=len(held),
            active=sol.active_mask.tolist(),
        )


def trial(spec, grid, src):
    tag, releases = spec
    m = Coadd(src, grid, tag, releases)
    opt = m.fit()
    actual = INPUT["secondary_kms_for_scoring"]
    measured = m.fit(actual)
    return dict(
        case=tag,
        plates=releases,
        optical=opt,
        at_measured_velocity=measured,
        predicted_minus_observed_kms=opt["k2"] - actual,
        cost=measured["chi2"] - opt["chi2"],
    )


def run(out, grid, workers):
    openwd.grid(grid, max_logg=8.0)
    src = rows(out / "css-spectra.csv")
    both = list(PLATES)
    specs = [("nominal", both), ("nominal", both[:1]), ("nominal", both[1:])] + [
        (tag, both)
        for tag in [
            "cool",
            "warm",
            "single",
            "static",
            "quadratures",
            "receding_primary",
            "curved",
            "small_radius",
            "large_radius",
            "hst",
            "openwd",
            "openwd_hst",
        ]
    ]
    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(partial(trial, grid=grid, src=src), specs))
    (out / "css-pressure.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--grid", type=Path, required=True)
    p.add_argument("--download", action="store_true")
    p.add_argument("--workers", type=int, default=3)
    a = p.parse_args()
    if a.download:
        fetch(a.out)
    run(a.out, a.grid, a.workers)
