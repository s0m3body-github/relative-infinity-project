"""Independent checks for the orientation, mutual torque, and orbital force."""

import unittest

import numpy as np
from scipy.spatial.transform import Rotation


class RigidPhysics(unittest.TestCase):
    def test_torque_is_negative_orbital_angular_momentum_change(self):
        from .physics import material, shape_effect

        moments, cosine, sine = material()
        direction = np.array([0.6, 0.0, 0.8])
        radius, size = 382000.0, 1738.0
        gradient, torque = shape_effect(direction, radius, size, cosine, sine)
        # Terms per unit attracting GM; gradient acts on the companion.
        np.testing.assert_allclose(
            torque * size**2, -np.cross(direction * radius, gradient), atol=1e-24
        )
        c, s = cosine.copy(), sine.copy()
        c[3:] = s[3:] = 0.0
        _, t = shape_effect(direction, radius, size, c, s)
        np.testing.assert_allclose(
            t, 3 * np.cross(direction, moments * direction) / radius**3, rtol=2e-12
        )

    def test_source_potential_rotation_derivative(self):
        from ..dynamics import harmonics
        from .physics import material, shape_effect

        _, c, s = material()
        n = np.array([0.64, 0.48, -0.6])
        axis = np.array([0.0, 1.0, 0.0])
        r, size = 6.0, 1.0

        def binding(angle):
            x = Rotation.from_rotvec(-angle * axis).apply(n)
            value = c[2, 0] * (3 * x[2] ** 2 - 1) / 2 + 3 * c[2, 2] * (
                x[0] ** 2 - x[1] ** 2
            )
            result = value / r**3
            for ell in (3, 4):
                result += harmonics(ell, x, c[ell, : ell + 1], s[ell, : ell + 1])[
                    0
                ] / r ** (ell + 1)
            return -result

        _, torque = shape_effect(n, r, size, c, s)
        self.assertAlmostEqual(
            float(torque @ axis), -(binding(1e-5) - binding(-1e-5)) / 2e-5, delta=2e-15
        )

    def test_initial_spin_rate_matches_differentiated_rotation(self):
        from contextlib import closing
        from pathlib import Path

        from jplephem.pck import PCK

        from .physics import rotation_seed

        file = Path("build/lunar-echo/moon_pa_de421_1900-2050.bpc")
        if not file.exists():
            self.skipTest("DE421 orientation kernel required for this numerical check")
        with closing(PCK.open(str(file))) as pck:
            t = 2286.0
            _q, w = rotation_seed(pck, t)
            step = 0.0005
            l = Rotation.from_quat(rotation_seed(pck, t - step)[0])
            r = Rotation.from_quat(rotation_seed(pck, t + step)[0])
            np.testing.assert_allclose(
                (l.inv() * r).as_rotvec() / (2 * step), w, atol=2e-9
            )

    def test_comoving_elastic_tide_changes_inertia_and_has_zero_self_torque(self):
        from .torque_balance import inertia_tide

        n = np.array([0.6, 0.8, 0.0])
        tensor = inertia_tide(n, 2.0)
        np.testing.assert_allclose(tensor @ n, -4 * n / 3, atol=1e-14)
        self.assertAlmostEqual(float(np.trace(tensor)), 0.0)
        np.testing.assert_allclose(np.cross(n, tensor @ n), 0.0, atol=1e-14)

    def test_coupled_orbit_agrees_with_existing_force_at_several_instants(self):
        from contextlib import closing
        from pathlib import Path

        from jplephem.pck import PCK
        from jplephem.spk import SPK

        from ..dynamics import Forcing
        from .fit import KERNEL, SPIN, START
        from .physics import material, rotation_seed
        from .propagation import derivative, environment

        if not Path(KERNEL).exists() or not Path(SPIN).exists():
            self.skipTest("Orbital force cross-check requires both DE421 kernels")
        with SPK.open(str(KERNEL)) as ep, closing(PCK.open(str(SPIN))) as pck:
            force = Forcing(ep, pck, START, START + 9, 0.125, "both")
            table = environment(ep, START, START + 9, 0.125)
            for days in (0.0, 2.0, 8.0):
                t = START + days
                state = np.subtract(
                    ep[3, 301].compute_and_differentiate(2451545.0, t),
                    ep[3, 399].compute_and_differentiate(2451545.0, t),
                ).ravel()
                q, w = rotation_seed(pck, t)
                y = np.r_[state, q, w]
                expected = force.rhs(t, state, 1.0, True)
                np.testing.assert_allclose(
                    derivative(days, y, 0.125, table, *material())[:6],
                    expected,
                    atol=4e-10,
                    rtol=0.0,
                )
