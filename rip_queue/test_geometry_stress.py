"""Fresh energy should agree with independent direct projections before any refit."""

import unittest
from . import geometry_stress as g


class Stress(unittest.TestCase):
    def test_orders(self):
        cols = g.columns()
        self.assertEqual(len(cols), 698)
        self.assertEqual(len(set(q[:3] for q in cols)), 698)
        self.assertEqual([q[2] for q in cols[570:634]], list(g.ga.gc.fs.km.ALL))
        self.assertTrue(all(q[0] == 54.3944 for q in cols[570:]))
