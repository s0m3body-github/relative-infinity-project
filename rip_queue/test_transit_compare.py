"""Third beam comparison of the larger coherent alternative and the retained fits."""

import unittest
from . import transit_compare as c


class Compare(unittest.TestCase):
    def test_reserved(self):
        for n in (34, 36):
            self.assertEqual(c.target(n, c.r.NEW), [])
            self.assertEqual(len(c.target(n, 54.3943)), 64)
            self.assertEqual(len(c.target(n, 54.3944)), 64)
