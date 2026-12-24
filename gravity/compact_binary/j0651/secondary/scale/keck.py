"""Measure the quadrature-minus-all Balmer-line contrast on independent Keck ESI pixels."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize

from ....strong_fall.moving_shell.stress.spectra import atmosphere, openwd
from .. import spectra
from .archive import HERE, rows

WINDOWS = ((4059.0, 4180.0), (4250.0, 4455.0), (4760.0, 4970.0))


class Line:
    def __init__(
        self,
        dataset,
        wave_grid,
        ts,
        gs,
        library,
        velocity,
        widths,
        window,
        aperture,
        degree,
    ):
        lo, hi = window
        use = np.any((dataset["wave"] >= lo) & (dataset["wave"] <= hi), axis=0)
        x = dataset["wave"][:, use]
        key, var = (
            ("wide", "wide_variance") if aperture == "wide" else ("flux", "variance")
        )
        self.y = dataset[key][:, use].copy()
        variance = dataset[var][:, use]
        valid = (
            (x >= lo)
            & (x <= hi)
            & np.isfinite(self.y)
            & np.isfinite(variance)
            & (variance > 0)
        )
        self.w = np.divide(1.0, variance, out=np.zeros_like(x), where=valid)
        self.y = np.where(valid, self.y, 0)
        pos = (2 * x - lo - hi) / (hi - lo)
        self.design = np.polynomial.legendre.legvander(pos, degree)
        self.ts, self.gs = ts, gs
        rest = x / (1 + velocity[:, None] / spectra.C_KMS)
        fine = np.arange(lo - 36.0, hi + 36.0, 0.30)
        native = np.reshape(
            [
                np.interp(fine, wave_grid, flux)
                for flux in library.reshape(-1, len(wave_grid))
            ],
            (*library.shape[:2], len(fine)),
        )
        native /= (fine / 4500.0) ** 2 * np.median(native)
        self.bank = np.empty((*native.shape[:2], *x.shape), dtype=np.float32)
        sigma = np.rint(widths * np.median(np.diff(x), axis=1) / 0.15).astype(int)
        for width in np.unique(sigma):
            select = sigma == width
            blurred = gaussian_filter1d(native, width * 0.15 / 0.30, axis=-1)
            location = (rest[select] - fine[0]) / 0.30
            idx = np.clip(np.floor(location).astype(int), 0, len(fine) - 2)
            frac = np.clip(location - idx, 0, 1)
            self.bank[:, :, select] = (
                blurred[:, :, idx] * (1 - frac) + blurred[:, :, idx + 1] * frac
            )
        m = self.template([16.53, 6.76])
        self.w *= np.abs((self.model(m) - self.y) * np.sqrt(self.w)) < 6
        self.npix = np.count_nonzero(self.w, axis=1)

    def template(self, pair):
        t, g = pair
        it = np.clip(np.searchsorted(self.ts, t) - 1, 0, len(self.ts) - 2)
        ig = np.clip(np.searchsorted(self.gs, g) - 1, 0, len(self.gs) - 2)
        a = (t - self.ts[it]) / (self.ts[it + 1] - self.ts[it])
        b = (g - self.gs[ig]) / (self.gs[ig + 1] - self.gs[ig])
        # Double precision preserves small shape differences during optimisation.
        lower = (
            self.bank[it, ig].astype(float) * (1 - b)
            + self.bank[it, ig + 1].astype(float) * b
        )
        upper = (
            self.bank[it + 1, ig].astype(float) * (1 - b)
            + self.bank[it + 1, ig + 1].astype(float) * b
        )
        return lower * (1 - a) + upper * a

    def model(self, template):
        design = self.design * template[:, :, None]
        coef = spectra.fit_linear(design, self.y, self.w)
        return np.einsum("ijk,ik->ij", design, coef)

    def costs(self, pair):
        return np.sum((self.model(self.template(pair)) - self.y) ** 2 * self.w, axis=1)

    def implant(self, quad, noise, inject):
        base = self.template([16.53, 6.76])
        cont = self.model(base) / base
        signal = (
            (self.template([16.03, 6.83]) - base) * quad[:, None] if inject else 0.0
        )
        self.y = (self.y if noise else cont * base) + cont * signal


def stack(lines, mask, starts):
    def score(p):
        return sum(line.costs(p)[mask].sum() for line in lines)

    bounds = [(10.5, 24.0), (5.5, 8.0)]
    sols = [
        minimize(
            score,
            p,
            bounds=bounds,
            method="Nelder-Mead",
            options={"xatol": 3e-5, "fatol": 5e-5, "maxiter": 250},
        )
        for p in starts
    ]
    good = [s for s in sols if s.success]
    if not good:
        raise ArithmeticError("No converged Keck pressure fit")
    best = min(good, key=lambda s: s.fun)
    t, g = best.x
    return dict(
        temperature_K=float(1000 * t),
        logg=float(g),
        chi2=float(best.fun),
        n_exposures=int(mask.sum()),
        pixels=int(sum(l.npix[mask].sum() for l in lines)),
        on_boundary=bool(min(t - 10.5, 24 - t, g - 5.5, 8 - g) < 0.001),
    )


def difference(pair):
    return np.array([pair[1][k] - pair[0][k] for k in ("temperature_K", "logg")])


def fit_case(case, keck, grid):
    meta = rows(keck / "esi-exposures.csv")
    bjd = np.array([float(r["mid_bjd_tdb"]) for r in meta])
    day = np.floor(bjd - 0.5).astype(int)
    cycle = np.floor((bjd - spectra.T0) * 86400 / spectra.P).astype(int)
    ph = spectra.phase(bjd)
    primary = json.loads((HERE.parent / "results/profiles.json").read_text())[
        "esi-default-linear"
    ]["primary_by_night"]
    v = np.empty(len(ph))
    for n in np.unique(day):
        m = day == n
        f = primary[str(n)]
        v[m] = (
            f["gamma"]
            - f["sine"] * np.sin(2 * np.pi * ph[m])
            + f["cosine"] * np.cos(2 * np.pi * ph[m])
        )
    quad = abs(v) > 500
    select = np.ones(len(v), bool)
    if case == "no_eclipse":
        select = np.minimum(abs(ph - 0.5), np.minimum(ph, 1 - ph)) > 0.07
    w, ts, gs, library = atmosphere.load(grid)
    ti, gi = ts >= 10500, gs >= 5.5
    width = np.array([float(r["median_arc_sigma_pix"]) for r in meta])
    width *= {"narrow_lsf": 0.85, "broad_lsf": 1.15}.get(case, 1.0)
    with np.load(keck / "esi.npz") as data:
        lines = [
            Line(
                data,
                openwd.air(w),
                ts[ti] / 1000,
                gs[gi],
                library[ti][:, gi],
                v,
                width,
                win,
                "wide" if case == "wide" else "default",
                2 if case == "curved" else 1,
            )
            for win in (WINDOWS[1:] if case == "gamma_beta" else WINDOWS)
        ]
    if case in ("noiseless_null", "noiseless_injected", "observed_injected"):
        for line in lines:
            line.implant(quad, case == "observed_injected", case != "noiseless_null")
    starts = [[16.53, 6.76], [13.0, 6.5], [19.5, 7.0]]

    def pair(mask, initials=None):
        return [
            stack(
                lines,
                m,
                (
                    starts
                    if initials is None
                    else [[f["temperature_K"] / 1000, f["logg"]]]
                ),
            )
            for m, f in zip((mask, mask & quad), initials or [None, None])
        ]

    main = pair(select)
    nights = {str(n): pair(select & (day == n)) for n in np.unique(day)}
    result = dict(
        case=case, fits=main, delta_K_dex=difference(main).tolist(), nights=nights
    )
    if case == "nominal":
        deletes = {}
        cov = np.zeros((2, 2))
        for n in np.unique(day):
            values = []
            for j in np.unique(cycle[day == n]):
                contrast = difference(pair(select & ~((day == n) & (cycle == j)), main))
                values.append(contrast)
                deletes[str(j)] = contrast.tolist()
            values = np.array(values)
            dm = values - values.mean(axis=0)
            cov += (len(values) - 1) / len(values) * (dm.T @ dm)
        result.update(
            delete_one_orbit=deletes,
            paired_covariance_K_dex=cov.tolist(),
            paired_errors=np.sqrt(np.diag(cov)).tolist(),
        )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("out", "grid", "keck"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    cases = (
        "nominal",
        "wide",
        "curved",
        "gamma_beta",
        "narrow_lsf",
        "broad_lsf",
        "no_eclipse",
        "noiseless_null",
        "noiseless_injected",
        "observed_injected",
    )
    with ProcessPoolExecutor(args.workers) as pool:
        results = list(
            pool.map(partial(fit_case, keck=args.keck, grid=args.grid), cases)
        )
    (args.out / "keck-pressure.json").write_text(json.dumps(results, indent=2) + "\n")
