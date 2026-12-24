"""One real direction of exchange on the two offset lengths."""

import unittest
import numpy as np
from . import radial_pair as p


class Pair(unittest.TestCase):
    def test_columns(self):
        w = p.r.wave("H", 4, 54.4, 6)
        for i in [12, 13]:
            res = p.solve(w, i)
            self.assertLess(res["error"], 1e-10)
            self.assertGreater(min(res["beta"].real), 0)
            self.assertLess(res["defect"], 1.0e-10)
            np.testing.assert_allclose(
                abs(res["diagonal"][:, w["visible"]]),
                abs(w["start"][:, w["visible"]]),
                rtol=0.0,
                atol=1.0e-11,
            )

    def test_profile(self):
        self.assertEqual(p.branch(12)[-1], -0.125)
        self.assertEqual(p.branch(13)[-1], 0.125)
        with self.assertRaises(ValueError):
            p.branch(19)
