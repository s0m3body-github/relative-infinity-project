"""Fit Balmer profiles and profile the stellar mass against the same detector bins."""

import numpy as np
from scipy.ndimage import gaussian_filter1d, convolve1d
from scipy.optimize import least_squares
from scipy.interpolate import RegularGridInterpolator

from . import atmosphere
from .coadd import WAVE, combine
from .reduce import C

WINDOWS = ((3750, 4000), (4020, 4175), (4255, 4450), (4770, 4960))
ANCHORS = np.linspace(WAVE[0], WAVE[-1], 7)
DV = 10.0
FINE = np.exp(np.arange(np.log(3690), np.log(5225), DV / C))
SAMPLE = np.arange(3700.0, 5215.0, 0.25)


class Library:
    def __init__(self, out, grid=None):
        w, t, g, models = atmosphere.load(out) if grid is None else grid
        self.t, self.g = t, g
        fl = models / (w / 4500) ** 2
        fl /= fl[:, :, np.argmin(abs(w - 4500))][:, :, None]
        self.fine = np.array([[np.interp(FINE, w, s) for s in row] for row in fl])

    def broaden(self, sigma, rotation=0, cubic=False):
        model = self.fine
        if rotation > 0:
            # Gray rotation kernel with a linear limb-darkening coefficient.
            u = np.arange(-int(rotation / DV), int(rotation / DV) + 1) * DV / rotation
            eps = 0.36
            k = 2 * (1 - eps) * np.sqrt(1 - u * u) + np.pi * eps * (1 - u * u) / 2
            model = convolve1d(model, k / k.sum(), axis=-1, mode="nearest")
        out = np.zeros((*model.shape[:2], len(SAMPLE)))
        # Blend each pair of neighbouring instrument kernels. Wavelength and smear
        # calibrations use only the lamp, slit, seeing and exposure ephemeris.
        for j, (a, s) in enumerate(zip(ANCHORS, sigma)):
            weights = np.interp(SAMPLE, ANCHORS, np.eye(len(ANCHORS))[j])
            which = np.flatnonzero(weights > 0)
            i = np.searchsorted(FINE, SAMPLE[which]) - 1
            sigma_pix = float(s / a * C / DV) if np.ndim(s) == 0 else len(s) / 8
            lo = max(0, i.min() - int(5 * sigma_pix) - 2)
            hi = min(len(FINE), i.max() + int(5 * sigma_pix) + 4)
            piece = model[:, :, lo:hi]
            blur = (
                gaussian_filter1d(piece, sigma_pix, axis=-1, mode="nearest")
                if np.ndim(s) == 0
                else convolve1d(piece, s, axis=-1, mode="nearest")
            )
            frac = (SAMPLE[which] - FINE[i]) / (FINE[i + 1] - FINE[i])
            out[:, :, which] = out[:, :, which] + weights[which] * (
                blur[:, :, i - lo] * (1 - frac) + blur[:, :, i - lo + 1] * frac
            )
        if cubic:

            def four(nodes, x):
                start = np.clip(np.searchsorted(nodes, x) - 2, 0, len(nodes) - 4)
                idx = np.arange(start, start + 4)
                weights = np.array(
                    [
                        np.prod(
                            [
                                (x - nodes[k]) / (nodes[i] - nodes[k])
                                for k in idx
                                if k != i
                            ]
                        )
                        for i in idx
                    ]
                )
                return idx, weights

            def interpolate(point):
                (it, wt), (ig, wg) = four(self.t, point[0]), four(self.g, point[1])
                return np.einsum("i,j,ijk->k", wt, wg, out[it[:, None], ig])

            return interpolate
        return RegularGridInterpolator((self.t, self.g), out)


class Profiles:
    def __init__(self, models, flux, error, degree=1, groups=(0, 1, 2, 3), core_cut=0):
        self.models = models
        self.windows = []
        self.degree = degree
        for group in groups:
            lo, hi = WINDOWS[group]
            use = (
                (WAVE >= lo)
                & (WAVE <= hi)
                & np.isfinite(error)
                & ~((WAVE > 3931) & (WAVE < 3936))
            )
            for line in (4861.33, 4340.47, 4101.74, 3970.07, 3889.05):
                use &= abs(WAVE - line) >= core_cut
            w = WAVE[use]
            basis = np.polynomial.legendre.legvander(
                (2 * w - lo - hi) / (hi - lo), degree
            )
            self.windows.append((w, flux[use], error[use], basis))

        self.fold = None

    def global_continuum(self):
        w, f, e, _ = zip(*self.windows)
        w, f, e = map(np.concatenate, (w, f, e))
        base = np.polynomial.legendre.legvander(
            2 * (w - w.min()) / (w.max() - w.min()) - 1, self.degree
        )
        self.windows = [(w, f, e, base)]

    def predict(self, p, held=False):
        t, g, v = p
        spectrum = self.models((t * 1000, g))
        doppler = np.sqrt((1 - v / C) / (1 + v / C))
        for w, f, e, base in self.windows:
            line = np.interp(w * doppler, SAMPLE, spectrum)
            design = base * line[:, None]
            training = (
                np.ones(len(w), bool)
                if self.fold is None
                else (np.floor((w - 3740) / 8).astype(int) % 5 != self.fold)
            )
            coef = np.linalg.lstsq(
                design[training] / e[training, None],
                f[training] / e[training],
                rcond=None,
            )[0]
            use = ~training if held else training
            yield w[use], f[use], e[use], design[use] @ coef

    def residual(self, p):
        return np.concatenate([(s - f) / e for _, f, e, s in self.predict(p)])

    def chi(self, p):
        r = self.residual(p)
        return r @ r

    def fit(self, hot=False, gravity=(5.01, 7.95)):
        bounds = ([12.5 if hot else 7.0, gravity[0], -180], [24.0, gravity[1], 180])
        solutions = [
            least_squares(
                self.residual,
                (t, 6.1, 0),
                bounds=bounds,
                x_scale=(0.2, 0.1, 20),
                ftol=1.0e-10,
            )
            for t in ((13.3, 17.0) if hot else (9.5, 10.4, 14.3))
        ]
        sol = min(solutions, key=lambda s: s.cost)
        chi = 2 * sol.cost
        dof = len(sol.fun) - len(sol.x) - (1 + self.degree) * len(self.windows)
        cov = np.linalg.inv(sol.jac.T @ sol.jac) * max(1, chi / dof)
        return dict(
            temperature=sol.x[0] * 1000,
            log_g=sol.x[1],
            shift_km_s=sol.x[2],
            sd_K=1000 * np.sqrt(cov[0, 0]),
            sd_dex=np.sqrt(cov[1, 1]),
            correlation=cov[0, 1] / np.sqrt(cov[0, 0] * cov[1, 1]),
            chi2=chi,
            dof=dof,
        )


def parameters(fit):
    return np.array([fit["temperature"] / 1000, fit["log_g"], fit["shift_km_s"]])


def measure(
    out,
    library,
    sample="selected",
    aperture=5,
    calibration="both",
    degree=1,
    groups=(0, 1, 2, 3),
    rotation=0,
    sigma_factor=1,
    core_cut=0,
    cubic=False,
    omit=None,
    kernels=False,
):
    flux, error, sigma, info = combine(
        out, sample, aperture, calibration, omit, kernels
    )
    prof = Profiles(
        library.broaden(sigma * sigma_factor, rotation, cubic),
        flux,
        error,
        degree,
        groups,
        core_cut,
    )
    return prof, dict(**prof.fit(), **info)
