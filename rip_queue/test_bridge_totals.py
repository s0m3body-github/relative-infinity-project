"""One projected flux budget per detector, with all channels through J=112."""

import unittest
from . import bridge_totals as t


class Totals(unittest.TestCase):
    def test_receive(self):
        for j in (4, 6, 9, 62, 107):
            z = t.c.packet("L", j)
            col = t.columns(z, j)
            self.assertEqual(
                [(a, l) for a, l, *_ in col], [(0, j), (1, j), (2, j - 1), (2, j + 1)]
            )
            self.assertAlmostEqual(col[0][2][0], z["start"][0, 0].real - 1.0)
            self.assertAlmostEqual(
                col[-1][3][1],
                z["start"][1, list(map(tuple, z["labels"])).index((10, j + 1))].imag,
            )
