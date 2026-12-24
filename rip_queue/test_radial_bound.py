"""Conservative one-sided ring excess under the preceding angular constraints."""

import unittest
import numpy as np
from . import radial_bound as b


class Bound(unittest.TestCase):
    def test_omissions(self):
        names = np.array(
            [
                "atom-H4/61:upper",
                "atom-H4/46:lower",
                "atom-A4/0:lower",
                "36-p2/105:upper",
                "34/n3/8:upper",
            ]
        )
        self.assertEqual(
            list(b.keep(names, "others")), [False, True, True, False, True]
        )
        self.assertEqual(
            list(b.keep(names, "absent")), [False, False, True, False, True]
        )

    def test_under(self):
        q = np.array([[1.0, -2.0, 3.0], [0.5, 0.4, 0.7]])
        u = b.objective(q, 1.0e-7, "free")
        self.assertTrue(np.all(u[:, 0] < np.min(q, axis=1)))
        self.assertTrue(np.all(u[:, 1] == 1))
