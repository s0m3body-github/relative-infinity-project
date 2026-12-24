import unittest
import numpy as np
from .lunar_alternatives import displaced


class LunarCalibration(unittest.TestCase):
    def test_displacements_follow_the_joint_early_fit(self):
        c = np.eye(15)
        c[0, 13] = c[13, 0] = 0.4
        c[13, 14] = c[14, 13] = -0.3
        p = np.arange(15, dtype=float)
        np.testing.assert_array_equal(displaced(p, c, 0), p)
        for k in range(1, 17):
            d = displaced(p, c, k) - p
            u = np.linalg.solve(c[-2:, -2:], d[-2:])
            np.testing.assert_allclose(d, c[:, -2:] @ u, atol=1e-14)
            self.assertAlmostEqual(d[-2:] @ u, (1 + (k - 1) // 8) ** 2)
