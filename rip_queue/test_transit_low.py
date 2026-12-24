"""Preserve original 16.5 and 30 eV measurements and calibrations."""

import unittest
from . import transit_low as lo


class Low(unittest.TestCase):
    def test_priority(self):
        for e, n, m in [(16.5, 37, 30), (30, 13, 12)]:
            cols = lo.columns(e)
            self.assertEqual(len(cols), 2 * m)
            self.assertEqual(len(lo.tp.gp.ds.rows()[str(e)]), n)
            for u, t, j, r in cols:
                self.assertEqual(e, u)
                self.assertTrue(r["priority"])
                self.assertLessEqual(abs(r["reference_signed"]), 1.0)
                self.assertIn(t, (34, 36))
        self.assertNotIn(16.5, [c[0] for c in lo.tp.columns()])
