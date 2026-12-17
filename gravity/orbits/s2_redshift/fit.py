"""Calibration of the sky frame, velocity zero points and pre-2018 orbit."""
import numpy as np
from scipy.linalg import solve_triangular
from scipy.spatial.distance import cdist

from . import observations

AU = 149597870700.0
YEAR = 31557600.0
KMS = AU / YEAR / 1000
LIGHT = 299792.458 / KMS
SOLAR_GM = 1.3271244004127942e20 * YEAR**2 / AU**3
# Broad optimizer starting guesses. Only training data enter the objective.
START = (4.0, 8.0, 16.0, 0.88, 18.38, 134.0, 66.0, 227.0)
LIMITS = ([1, 4, 14, 0.6, 17, 100, 20, 180], [8, 12, 19, 0.97, 20, 165, 110, 270])


class Calibration:
    def __init__(
        self,
        include_late_rv=False,
        include_late_sky=False,
        correlation=0.0,
        rtol=2e-10,
        astrometry=None,
        keep_confused=False,
    ):
        self.rv = observations.spectra()
        ast = observations.positions() if astrometry is None else astrometry
        # The authors exclude the confused bright Sgr A* epoch, retained in Data S2.
        ast = [r for r in ast if keep_confused or r[0] != "2018-09-03"]
        self.na = len(ast)
        self.dates = (
            np.array([r[1] for r in ast] + [r.mjd for r in self.rv]) - 51544.5
        ) / 365.25
        self.a = np.array([include_late_sky or r[0] < "2018" for r in ast])
        self.b = np.array([include_late_rv or r.date < "2018" for r in self.rv])
        self.late = np.array([r.date >= "2018" for r in self.rv])
        self.x, self.sx, self.y, self.sy = (
            np.array([r[k] * 1000 for r in ast]) for k in range(2, 6)
        )
        self.v = np.array([r.velocity for r in self.rv])
        self.sv = np.array([r.sigma for r in self.rv])
        self.nirc = np.array([r.instrument == "NIRC2" for r in self.rv])
        sky = np.column_stack([self.x[self.a], self.y[self.a]])
        rho = (1 - correlation) * np.eye(len(sky)) + correlation * np.exp(
            -cdist(sky, sky) / 28.0
        )
        self.chol = np.linalg.cholesky(rho)
        self.rtol = rtol
        self.obs = self.white(self.x, self.y, self.v)
        t = self.dates[: self.na]
        za, zv = np.zeros(self.na), np.zeros(len(self.rv))
        self.design = np.column_stack(
            [
                self.white(*cols)
                for cols in [
                    (za + 1, za, zv),
                    (t, za, zv),
                    (za, za + 1, zv),
                    (za, t, zv),
                    (za, za, zv + 1),
                    (za, za, self.nirc),
                ]
            ]
        )

    def white(self, x, y, v):
        def sky(res, err):
            return solve_triangular(
                self.chol, (res / err)[self.a], lower=True, check_finite=False
            )

        return np.r_[sky(x, self.sx), sky(y, self.sy), (v / self.sv)[self.b]]
