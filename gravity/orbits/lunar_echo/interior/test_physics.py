import unittest

import numpy as np
from numpy.testing import assert_allclose

from .physics import core_exchange, tensor_gradient, tide_tensor


class InteriorMechanics(unittest.TestCase):
    def test_rigid_limit_of_momentum_equations(self):
        from contextlib import closing

        from jplephem.pck import PCK
        from jplephem.spk import SPK

        from ..rotation import fit as rigid
        from ..rotation.physics import material
        from ..rotation.propagation import derivative, environment
        from .physics import rhs

        with (
            SPK.open(str(rigid.KERNEL)) as ep,
            closing(PCK.open(str(rigid.SPIN))) as pck,
        ):
            base = rigid.initial(ep, pck, np.zeros(13))
            table = environment(ep, rigid.START, rigid.START + 1, 0.25)
        moments, cc, ss = material()
        y = np.r_[base[:10], moments * base[10:], np.zeros(3)]
        expected = derivative(0.0, base, 0.25, table, moments, cc, ss)
        actual = rhs(
            0.0, y, 0.25, table, moments, cc, ss, np.zeros(3), -1.0, 0.0, 0.02405
        )
        assert_allclose(actual[:10], expected[:10], atol=2e-14)
        assert_allclose(actual[10:13] / moments, expected[10:], atol=2e-14)

    def test_spherical_shell_polar_moment(self):
        from .physics import shell_moment

        self.assertAlmostEqual(shell_moment(0.0, 1.0, 1.0), 8 * np.pi / 15)
        self.assertAlmostEqual(
            shell_moment(0.7, 1.0, 2.0) + shell_moment(0.0, 0.7, 2.0),
            shell_moment(0.0, 1.0, 2.0),
        )

    def test_retarded_tensor_changes_sign_of_offdiagonal_on_reversing_motion(self):
        r = np.array([4.0, 0.0, 0.0])
        v = np.array([0.0, 0.3, 0.0])
        static, d = tide_tensor(r, v, 2.0)
        eps = 1.0e-5
        hi = tide_tensor(r + eps * v, v, 2.0)[0]
        lo = tide_tensor(r - eps * v, v, 2.0)[0]
        assert_allclose(d, (hi - lo) / (2 * eps), atol=1e-12)
        self.assertAlmostEqual(np.trace(static), 0.0)
        self.assertGreater((static - 0.1 * d)[0, 1], 0.0)

    def test_shape_force_and_torque_are_from_same_potential(self):
        n = np.array([0.6, 0.8, 0.0])
        inertia = np.diag([-0.004, 0.003, 0.001])
        g, torque = tensor_gradient(inertia, n)

        def potential(x):
            return -1.5 * (x @ inertia @ x) / np.linalg.norm(x) ** 5

        eps = 1.0e-5
        derivative = [
            (potential(n + eps * e) - potential(n - eps * e)) / (2 * eps)
            for e in np.eye(3)
        ]
        assert_allclose(g, derivative, atol=1e-11)
        assert_allclose(torque, -np.cross(n, g), atol=1e-14)

    def test_internal_torque_and_energy_balance(self):
        w = np.array([0.4, -0.1, 0.6])
        c = np.array([-0.2, 0.3, 0.64])
        inertia = np.array([0.12, 0.12, 0.14])
        m, hdot_c = core_exchange(w, c, inertia, 0.07)
        hc = inertia * c
        assert_allclose(m + hdot_c + np.cross(w, hc), 0.0, atol=1e-14)
        # Work includes the rotating aspherical core's transport term.
        self.assertAlmostEqual(w @ m + c @ hdot_c, -0.07 * ((c - w) @ (c - w)))
        m0, dc0 = core_exchange(w, c, inertia, 0.0)
        self.assertAlmostEqual(w @ m0 + c @ dc0, 0.0)
