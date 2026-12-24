import unittest

import numpy as np
from scipy.spatial.transform import Rotation

from ..rotation.propagation import MASSES, MOON_RADIUS, TOTAL
from .physics import figure_load, figure_potential, precession


class Attitude(unittest.TestCase):
    def test_figure_torque_from_the_mass_elements(self):
        from gravity.orbits.geodetic.material.tides import tidal_torque, zonal_hessian

        from ..rotation.propagation import EARTH_RADIUS, EARTH_ZONAL

        # Each entry represents two opposite points with the stated total mass fraction.
        masses = [
            (0.375, (1.0, 1 / 3, 0.0)),
            (0.25, (0.5, 1.0, -0.5)),
            (0.375, (0.0, 0.2, 1.2)),
        ]
        covariance = sum(m * np.outer(x, x) for m, x in masses)
        inertia = np.eye(3) * np.trace(covariance) - covariance
        r = np.array([202301.0, -282012.0, 130213.0])
        pole = np.array([0.6, 0.0, 0.8])
        d = np.linalg.norm(r)
        field = zonal_hessian(r / d, pole)
        moment = np.array(tidal_torque(field, masses), dtype=float)
        scale = MASSES[9] * 86400**2 * EARTH_ZONAL[0] * EARTH_RADIUS**2 / d**5
        _, forecast_torque = figure_load(r, pole, inertia)
        np.testing.assert_allclose(moment, forecast_torque / scale, rtol=2.0e-14)

    def test_virtual_work(self):
        r = np.array([202301.0, -282012.0, 130213.0])
        p = np.array([0.6, 0.0, 0.8])
        inertia = np.diag([0.389, 0.392, 0.393])
        a, t = figure_load(r, p, inertia)
        for k, unit in enumerate(np.eye(3)):
            h = 0.5
            du = (
                figure_potential(r + h * unit, p, inertia)
                - figure_potential(r - h * unit, p, inertia)
            ) / (2 * h)
            self.assertAlmostEqual(a[k] / (-TOTAL * 86400**2 * du), 1.0, places=6)
            d = 1.0e-5
            rot = Rotation.from_rotvec(d * unit).as_matrix()
            du = (
                figure_potential(rot.T @ r, rot.T @ p, inertia)
                - figure_potential(rot @ r, rot @ p, inertia)
            ) / (2 * d)
            self.assertAlmostEqual(
                t[k] / (-MASSES[9] * 86400**2 * du / MOON_RADIUS**2), 1.0, places=6
            )
        np.testing.assert_allclose(figure_load(r, p, np.eye(3)), 0.0, atol=1.0e-28)
        a2, t2 = figure_load(-r, -p, inertia)
        np.testing.assert_allclose(a2, -a)
        np.testing.assert_allclose(t2, t)

    def test_printed_vector_order_and_reversal(self):
        r = np.array([384400.0, 0.0, 0.0])
        v = np.array([0.0, 90000.0, 0.0])
        nu = precession(r, v, np.array([-1.5e8, 0.0, 0.0]))
        self.assertLess(nu[2], 0.0)
        np.testing.assert_allclose(precession(r, -v, np.array([-1.5e8, 0.0, 0.0])), -nu)

    def test_two_point_mass_expansion(self):
        from ..rotation.propagation import EARTH_RADIUS, EARTH_ZONAL

        r = np.array([220300.0, -283012.0, 132517.0])
        p = np.array([0.6, 0.0, 0.8])
        axis = np.array([0.36, 0.48, 0.8])
        size = 110.0

        def earth(pos):
            d = np.linalg.norm(pos)
            return (
                EARTH_ZONAL[0]
                * EARTH_RADIUS**2
                / (2 * d**3)
                * (3 * (p @ pos / d) ** 2 - 1)
            )

        observed = (earth(r + size * axis) + earth(r - size * axis)) / 2 - earth(r)
        I = (np.eye(3) - np.outer(axis, axis)) * (size / MOON_RADIUS) ** 2
        self.assertAlmostEqual(figure_potential(r, p, I) / observed, 1.0, places=5)
