"""The earlier contact and the scale identities are independent controls."""
import unittest
import numpy as np
from . import internal as m
from ..dressing import contact


class InternalTransfer(unittest.TestCase):
    def test_constant_matrix_recovers_old_force(self):
        for count in (1, 2, 3):
            run = m.rest(count, "medium", True)
            old = contact.response(count, 0., "induced")
            np.testing.assert_allclose(run["masses"], contact.prepare(count)[0].masses, atol=1e-9)
            np.testing.assert_allclose(run["potential"], old["potential"], atol=1e-8)
            np.testing.assert_allclose(run["ratios"], old["ratios"], atol=1e-5)
            self.assertFalse(run["flags"])

    def test_exchange_strength_and_homogeneity(self):
        for count in (1, 2, 3):
            run = m.rest(count, "medium")
            self.assertGreater(run["g"], contact.prepare(count)[1])
            self.assertGreater(run["margin"], 0.)
            self.assertLess(run["kernel_log_leg_max"], 0.)
            np.testing.assert_allclose(np.sum(run["charges"], axis=1), run["masses"], atol=1e-6)
            self.assertFalse(run["flags"])

    def test_perturbation_and_boost_control(self):
        run = m.perturb(2, 0)
        self.assertLess(run["max_error"], 1e-6)
        np.testing.assert_allclose(m.motion(2, "medium", .1)["local_error"], 0., atol=1e-9)
