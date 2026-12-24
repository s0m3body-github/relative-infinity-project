"""Measure angular radius in ten survey passbands, with reddening and common zero points."""

import csv
import xml.etree.ElementTree as ET
import numpy as np
from scipy.optimize import least_squares
from scipy.integrate import trapezoid
from . import atmosphere, catalogues

RAD_PER_UAS = np.pi / (180 * 3600 * 1.0e6)
SOFTENING = dict(zip("ugriz", np.array([1.4, 0.9, 1.2, 1.8, 7.4]) * 1.0e-10))
MAG = np.log(10) / 2.5


def extinction(w, rv):
    # Cardelli, Clayton & Mathis (1989), A_lambda/E(B-V), optical and near IR.
    x = 1.0e4 / w
    y = x - 1.82
    a = np.polynomial.polynomial.polyval(
        y, [1, 0.17699, -0.50447, -0.02427, 0.72085, 0.01979, -0.77530, 0.32999]
    )
    b = np.polynomial.polynomial.polyval(
        y, [0, 1.41338, 2.28305, 1.07233, -5.38434, -0.62251, 5.30260, -2.09002]
    )
    # Blue edge of u extends just into their near-UV regime (3.3 < x < 5.9).
    a = np.where(x > 3.3, 1.752 - 0.316 * x - 0.104 / ((x - 4.67) ** 2 + 0.341), a)
    b = np.where(x > 3.3, -3.09 + 1.825 * x + 1.206 / ((x - 4.62) ** 2 + 0.263), b)
    return np.where(x < 1.1, (rv * 0.574 - 0.527) * x**1.61, rv * a + b)


def nanomaggies(survey, band, magnitude, err):
    if survey == "sdss":
        b = SOFTENING[band]
        a = -MAG * magnitude - np.log(b)
        offset = {"u": -0.04, "z": 0.02}.get(band, 0)
        fac = 2 * b * 1.0e9 * np.exp(-MAG * offset)
        return fac * np.sinh(a), fac * np.cosh(a) * MAG * err
    f = 1.0e9 * np.exp(-MAG * magnitude)
    return f, f * MAG * err


class Photometry:
    def __init__(self, out, grid=None):
        self.rows = catalogues.photometry(out)
        with (out / "forced_mean.csv").open() as f:
            (forced,) = [
                row for row in csv.DictReader(f) if row["objID"] == "113440571818424261"
            ]
        self.forced = {
            b: tuple(
                float(forced[b + k]) * 1.0e9 / 3631 for k in ("FPSFFlux", "FPSFFluxErr")
            )
            for b in "grizy"
        }
        w, t, g, models = atmosphere.load(out) if grid is None else grid
        self.atmosphere = atmosphere.interpolate(t, g, models)
        self.wave = w
        self.bands = []
        for survey, b, _, _ in self.rows:
            tree = ET.parse(out / "filters" / f"{survey}-{b}.xml")
            wl, trans = np.array(
                [[float(e.text) for e in row] for row in tree.findall(".//{*}TR")]
            ).T
            use = w[(w > wl[0]) & (w < wl[-1])]
            nodes = np.union1d(wl, use)
            throughput = np.interp(nodes, wl, trans) / nodes
            self.bands.append((nodes, throughput / trapezoid(throughput, nodes)))

    def fit(self, t, g, rv=3.1, sample="both", band_floor=0.02, gray=0.01, forced=True):
        flux = self.atmosphere((t, g))
        systems = list(
            dict.fromkeys(r[0] for r in self.rows if sample in ("both", r[0]))
        )
        # Fit an angular RADIUS in microarcseconds and E(B-V); allow each
        # survey a common gray offset in addition to independent band terms.
        band_models = []
        surveys = []
        observations = []
        uncert = []
        for (s, b, m, dm), (wl, weights) in zip(self.rows, self.bands):
            f, e = nanomaggies(s, b, m, dm)
            if forced and s == "ps1":
                f, e = self.forced[b]
            observations.append(f)
            uncert.append(np.hypot(e, MAG * f * band_floor))
            band_models.append(
                (wl, weights * np.interp(wl, self.wave, flux), extinction(wl, rv))
            )
            surveys.append(s)
        ids = np.array([i for i, s in enumerate(surveys) if s in systems])
        obs = np.array(observations)
        err = np.array(uncert)

        def predict(p):
            theta, ebv = p[:2]
            gain = 4 * np.pi * (theta * RAD_PER_UAS) ** 2 / (3631.0e-23) * 1.0e9
            zp = dict(zip(systems, p[2:]))
            return np.array(
                [
                    gain
                    * np.exp(-MAG * zp.get(s, 0))
                    * trapezoid(spec * np.exp(-MAG * ebv * dust), wl)
                    for s, (wl, spec, dust) in zip(surveys, band_models)
                ]
            )

        def residual(p):
            return np.r_[(predict(p)[ids] - obs[ids]) / err[ids], p[2:] / gray]

        init = [0.15, 0.18] + [0] * len(systems)
        sol = least_squares(
            residual,
            init,
            bounds=([0.02, 0] + [-0.2] * len(systems), [1.0, 1] + [0.2] * len(systems)),
        )
        dof = len(ids) - 2
        chi = sol.fun @ sol.fun
        cov = np.linalg.inv(sol.jac.T @ sol.jac)
        model = predict(sol.x)
        return dict(
            radius_uas=sol.x[0],
            ebv=sol.x[1],
            radius_se=cov[0, 0] ** 0.5,
            ebv_se=cov[1, 1] ** 0.5,
            correlation=cov[0, 1] / np.sqrt(cov[0, 0] * cov[1, 1]),
            dof=dof,
            chi2=chi,
            gray_mag=dict(zip(systems, sol.x[2:])),
            bands=[
                dict(
                    survey=s,
                    band=b,
                    used=i in ids,
                    measured_nanomaggies=obs[i],
                    predicted_nanomaggies=model[i],
                    se=err[i],
                    residual_se=(model[i] - obs[i]) / err[i],
                )
                for i, (s, b, *_) in enumerate(self.rows)
            ],
        )
