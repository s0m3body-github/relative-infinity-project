"""Price the same orbital interventions on the full coherent library."""

import unittest
from . import transit_pool as p


class Pool(unittest.TestCase):
    def test_labels(self):
        cols = p.columns()
        self.assertEqual(len(cols), 1338)
        self.assertEqual(len(set(k[:3] for k in cols)), 1338)
        self.assertEqual(cols[:826], p.tp.columns())
        self.assertEqual(
            [x[:2] for x in cols[826::64]], [(f"{k}-{e}", n) for n, k, e in p.r.tests()]
        )
        self.assertNotIn(p.r.NEW, [c[0] for c in cols])
