"""Both Fletcher reductions share one pair of positive count sums."""

import unittest
import numpy as np
from . import resolved_joint as rj


class Joint(unittest.TestCase):
    def test_signed(self):
        pair = np.array([[3.0, 1.0], [1.0, 2.0]])
        for k, r in rj.spin_rows(57):
            z = rj.spin_counts(pair)
            for x, q in zip(z, pair, strict=True):
                expected = rj.rs.ds.sw.ar.f.score(
                    rj.spin.asymmetry(q), rj.FLETCHER["57"]
                )[k]
                self.assertAlmostEqual(
                    rj.rs.ds.et.signed([r], x[0] / x[1])[0] * 2, expected
                )
