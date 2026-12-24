"""Preserve training and every named control in each nested fit."""

import unittest
from . import transit_score as ts


class Score(unittest.TestCase):
    def test_sizes(self):
        cols = ts.tp.columns()
        self.assertEqual(
            [
                len(ts.indices(cols, k))
                for k in ("nominal", "ten", "all", "fresh", "both")
            ],
            [314, 442, 570, 698, 826],
        )
        self.assertTrue(
            all(c[0] != 54.3943 for c in [cols[i] for i in ts.indices(cols, "fresh")])
        )
