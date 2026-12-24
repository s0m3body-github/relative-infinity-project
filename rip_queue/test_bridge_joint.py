"""Which part of the original calibration is retained in each solve?"""

import unittest
import numpy as np
from . import bridge_joint as j


class Joint(unittest.TestCase):
    def test_select(self):
        names = np.array(
            ["34/0:lower"] * 1900
            + ["offset/1:upper"] * 1536
            + ["target-L/2:upper"] * 128
        )
        names[128:640] = "36-0.01/0:lower"
        for n in (694, 950, 1718):
            use = j.rows(names, n, 1)
            self.assertEqual(use.sum(), 2 * (n + 64))
            self.assertTrue(use[-1])
            self.assertTrue(use[1899])
            self.assertEqual(use[128], n != 694)
