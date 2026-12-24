"""When a restricted fit passes, the omitted readings must remain visible."""

import unittest
import numpy as np
from . import geometry_verify as gv


class Verify(unittest.TestCase):
    def test_orders(self):
        cols = gv.ga.columns()
        for tag in ("nominal", "ten", "main", "all"):
            sel = gv.ga.use(cols, tag)
            t = {
                "weights": [[2, 1.0]],
                "all_signed": np.arange(570),
                "full_signed": sel,
            }
            names = [v[:3] for v in cols]
            s = gv.subset(names, t, tag)
            self.assertEqual(len(s["signed"]), 35)
            np.testing.assert_array_equal(
                s["signed"], [names.index(t) for t in gv.ga.gp.labels()]
            )
