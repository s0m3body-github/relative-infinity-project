"""A third-shell S state has a single outgoing orbital per J."""

import unittest
from . import g_terms as g


class Terms(unittest.TestCase):
    def test_indices(self):
        a = g.p.rec.assemble("A", "base")
        old, ref, jobs, tail = g.modes(a)
        self.assertEqual(len(jobs), 16)
        self.assertEqual(len(old), 113)
        self.assertAlmostEqual(
            ref.sum() + tail, g.p.third.Third(a).check["prediction"][17], 10
        )
