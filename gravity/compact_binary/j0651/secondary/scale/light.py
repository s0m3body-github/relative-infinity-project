"""Calibrate the two-star angular radius without Gaia and predict its signed parallax."""

import argparse
from functools import lru_cache, partial
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
from scipy.integrate import trapezoid
from scipy.optimize import least_squares

from ....strong_fall.moving_shell.stress.spectra import atmosphere
from ....strong_fall.moving_shell.stress.spectra.photometry import (
    extinction,
    nanomaggies,
    MAG,
    RAD_PER_UAS,
)
from ..quadrature import geometry as geo
from . import physical, surface
from .archive import HERE, rows


class Fluxes:
    def __init__(self, grid, t, g, t2=8700.0):
        w, ts, gg, gridflux = atmosphere.load(grid)
        inter = atmosphere.interpolate(ts, gg, gridflux)
        pri, sec = inter([[t, g], [t2, 7.83]])
        self.bands = []
        self.intensity = []
        self.edust = np.linspace(0, 0.35, 71)
        self.survey = rows(HERE / "data/survey-fluxes.csv")
        epochs = rows(HERE / "data/ps1-epochs.csv")
        self.obs = []
        self.err = []
        self.forced = []
        self.group = []
        self.offset = []
        self.n = []
        for r in self.survey:
            name, b = r["survey"], r["band"]
            self.bands.append((name, b))
            self.group.append(int(name == "ps1"))
            tree = ET.parse(grid / "filters" / f"{name}-{b}.xml")
            wav, tr = np.array(
                [[float(e.text) for e in row] for row in tree.findall(".//{*}TR")]
            ).T
            x = np.union1d(wav, w[(w > wav[0]) & (w < wav[-1])])
            weight = np.interp(x, wav, tr) / x
            weight /= trapezoid(weight, x)
            trans = np.exp(-MAG * extinction(x, 3.1)[None, :] * self.edust[:, None])
            self.intensity.append(
                [
                    trapezoid(trans * (weight * np.interp(x, w, f)), x, axis=1)
                    for f in (pri, sec)
                ]
            )
            if name == "sdss":
                f, e = nanomaggies(name, b, float(r["value"]), float(r["sd"]))
                self.offset.append(float(r["field_mjd"]))
                self.n.append(1)
            else:
                sample = [
                    p
                    for p in epochs
                    if "grizy"[int(p["filterID"]) - 1] == b
                    and float(p["psfQfPerfect"]) > 0.85
                    and float(p["psfFluxErr"]) > 0
                ]
                fv = np.array([float(p["psfFlux"]) for p in sample]) * 1e9 / 3631.0
                errors = (
                    np.array([float(p["psfFluxErr"]) for p in sample]) * 1e9 / 3631.0
                )
                f = fv.mean()
                e = max(
                    np.linalg.norm(errors) / len(errors),
                    fv.std(ddof=1) / np.sqrt(len(fv)),
                )
                self.offset.append(0)
                self.n.append(len(sample))
            self.obs.append(f)
            self.err.append(e)
            self.forced.append(
                f if name == "sdss" else float(r["value"]) * 1e9 / 3631.0
            )
        self.offset = np.array(self.offset)
        self.offset[:5] = (self.offset[:5] - self.offset[2]) * 86400 / geo.P
        self.obs = np.array(self.obs)
        self.err = np.array(self.err)
        self.group = np.array(self.group)
        self.intensity = np.array(self.intensity)

    def fit(self, t, k2, variant="nominal"):
        r1, r2, inc = t[:3]
        q = t[9] / k2
        use = (
            np.flatnonzero(self.group == 1) if variant == "ps1_only" else np.arange(10)
        )
        obs = np.array(self.forced) if variant == "forced" else self.obs
        sd = np.hypot(self.err, 0.02 * MAG * obs)
        sph = variant == "sphere"
        bandshapes = {}
        for band in ("g", "r"):
            curves = geo.templates(
                r1, r2, inc, q, band, "sphere" if sph else "roche", 512, "sparse", 0.36
            )
            shape = []
            for i, (r, mratio) in enumerate(((r1, q), (r2, 1 / q))):
                if sph:
                    area = 1.0
                else:
                    _, _, _, gravity, normal, da = surface.elements(r, mratio, 16)
                    u1, u2 = geo.LD[band][i]
                    a = np.deg2rad(inc)
                    mu = np.maximum(0, normal @ np.array([0, np.sin(a), np.cos(a)]))
                    dark = (gravity * r * r) ** 0.36
                    dark /= np.average(dark, weights=da)
                    area = (
                        4
                        * np.sum(
                            da
                            * mu
                            * dark
                            * (1 - u1 * (1 - mu) - u2 * (1 - np.sqrt(mu)))
                        )
                        / (r * r * (1 - u1 / 3 - u2 / 5))
                    )
                shape.append((curves[i], area))
            bandshapes[band] = shape
        fixed = variant == "fixed_dust"
        only = variant == "ps1_only"
        groups = np.unique(self.group[use])
        phased = not only
        # Average each Sloan shutter before fitting its common scan phase. The band
        # offsets are known. Pan-STARRS bands use their phase-averaged flux.
        phase_grid = np.linspace(0, 1, 4097)
        response = np.empty((len(phase_grid), len(self.bands), 2))
        for k, (survey, band) in enumerate(self.bands):
            for i, (curve, area) in enumerate(
                bandshapes["g" if band in ("g", "u") else "r"]
            ):
                response[:, k, i] = area * (
                    geo.integrated(curve, phase_grid + self.offset[k], 53.9 / geo.P)
                    if survey == "sdss"
                    else curve[1][-1]
                )

        def predictions(p):
            theta = p[0]
            j = 1
            e = 0.0706 if fixed else p[j]
            j += int(not fixed)
            ph = p[j] if phased else 0.0
            j += int(phased)
            z = np.zeros(2)
            z[groups] = p[j:]
            dust_idx = min(int(e / 0.005), len(self.edust) - 2)
            f = (e - self.edust[dust_idx]) / 0.005
            h = (1 - f) * self.intensity[:, :, dust_idx] + f * self.intensity[
                :, :, dust_idx + 1
            ]
            term = (ph % 1) * (len(phase_grid) - 1)
            index = min(int(term), len(phase_grid) - 2)
            frac = term - index
            levels = (1 - frac) * response[index] + frac * response[index + 1]
            model = h[:, 0] * levels[:, 0] + (r2 / r1) ** 2 * h[:, 1] * levels[:, 1]
            return (
                model
                * np.exp(-MAG * z[self.group])
                * 4
                * np.pi
                * (theta * RAD_PER_UAS) ** 2
                * (1e9 / (3631e-23))
            )

        def residual(p):
            return np.r_[
                (predictions(p)[use] - obs[use]) / sd[use], p[-len(groups) :] / 0.01
            ]

        results = []
        for ph in np.arange(48) / 48 if phased else (0.0,):
            start = (
                [0.16]
                + ([] if fixed else [0.065])
                + ([ph] if phased else [])
                + [0.0] * len(groups)
            )
            low = (
                [0.03]
                + ([] if fixed else [0])
                + ([-0.5] if phased else [])
                + [-0.12] * len(groups)
            )
            high = (
                [0.5]
                + ([] if fixed else [0.35])
                + ([1.5] if phased else [])
                + [0.12] * len(groups)
            )
            sol = least_squares(residual, start, bounds=(low, high))
            results.append(sol)
        sol = min(results, key=lambda s: s.fun @ s.fun)
        p = sol.x
        chi = float(sol.fun @ sol.fun)
        dof = len(sol.fun) - len(p)
        cov = np.linalg.pinv(sol.jac.T @ sol.jac) * max(1.0, chi / dof)
        pred = predictions(p)
        minima = []
        if phased:
            j = 1 + int(not fixed)
            for trial in sorted(results, key=lambda fit: fit.fun @ fit.fun):
                phi = float(trial.x[j] % 1)
                if all(abs((phi - v["phase"] + 0.5) % 1 - 0.5) > 0.003 for v in minima):
                    minima.append(
                        dict(
                            phase=phi,
                            theta_uas=float(trial.x[0]),
                            chi2=float(trial.fun @ trial.fun),
                        )
                    )
        return dict(
            phase_minima=minima,
            theta_uas=float(p[0]),
            theta_sd=float(np.sqrt(cov[0, 0])),
            ebv=float(0.0706 if fixed else p[1]),
            chi2=chi,
            dof=dof,
            parallax_mas=physical.parallax(p[0], geo.P, t[9], k2, r1, inc),
            band_labels=[s + "-" + b for s, b in self.bands],
            measurements=obs.tolist(),
            errors=sd.tolist(),
            predictions=pred.tolist(),
            epoch_counts=self.n,
            used=use.tolist(),
        )


@lru_cache(maxsize=12)
def phot(grid, t, g, t2=8700.0):
    return Fluxes(grid, t, g, t2)


def check(spec, out, grid):
    row, tag, t1, surface_g, variant, t2 = spec
    if tag.startswith("profile-"):
        point = row["profile"][int(tag[8:])]
        f = dict(theta=point[5], k2=point[0])
    elif tag == "optical":
        f = row["optical"]
    else:
        f = row["clock"][tag]
    result = phot(grid, t1, surface_g, t2).fit(f["theta"], f["k2"], variant)
    ast = rows(HERE / "data/gaia.csv")[-1]
    measured = float(ast["parallax_mas"])
    bias = float(ast["tentative_bias_mas"])
    residual = result["parallax_mas"] - (measured - bias)
    return dict(
        shape=row["shape"],
        source=row["source"],
        source_fit=tag,
        t1=t1,
        logg=surface_g,
        t2=t2,
        photometry=variant,
        k2=f["k2"],
        optical_cost=(point[1] if tag.startswith("profile-") else None),
        gaia_raw_residual_mas=result["parallax_mas"] - measured,
        gaia_bias_corrected_residual_mas=residual,
        **result,
    )


def run(grid, out, workers):
    joint = json.loads((out / "joint-pressure.json").read_text())
    nom = json.loads((out / "sloan-nominal.json").read_text())["fit"]
    specs = []
    temp = {
        "sloan": (nom["params"][0] * 1000, nom["params"][1]),
        "hermes_keck": (16530.0, 6.76),
        "gianninas_keck": (16340.0, 6.81),
    }
    for r in joint:
        if r["shape"] not in ("roche", "free_modulation") or r["source"] not in temp:
            continue
        t, g = temp[r["source"]]
        for tag in ("optical", "reference", "candidate", "quarter"):
            specs.append((r, tag, t, g, "nominal", 8700.0))
        if r["source"] == "sloan":
            specs.extend(
                (r, "profile-" + str(j), t, g, "nominal", 8700.0)
                for j, point in enumerate(r["profile"])
                if point[1] <= 4
            )
        if r["source"] == "sloan" and r["shape"] == "roche":
            specs.extend(
                (r, "optical", t, g, mode, 8700.0)
                for mode in ("forced", "ps1_only", "fixed_dust", "sphere")
            )
            specs.extend(
                (r, "optical", t + dt, g + dg, "nominal", ts)
                for dt, dg, ts in [
                    (-350, 0, 8700),
                    (350, 0, 8700),
                    (0, 0, 8200),
                    (0, 0, 9200),
                    (0, -0.17, 8700),
                    (0, 0.17, 8700),
                ]
            )
    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(partial(check, out=out, grid=grid), specs))
    (out / "angular-radius.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--grid", type=Path, required=True)
    p.add_argument("--workers", type=int, default=5)
    a = p.parse_args()
    run(a.grid, a.out, a.workers)
