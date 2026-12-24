"""Both radial sizes, f addition, spin accounting and the high-order cross term."""

import unittest
from . import bridge_compare as c


class Compare(unittest.TestCase):
    def test_rectangle(self):
        y = c.effects(dict(L=2.0, A=1.0, B=3.0, H=1.5))
        self.assertEqual(y["interaction"], -0.5)
        self.assertEqual(y["radial"], 0.75)
        self.assertEqual(y["remove_f"], 1.25)
        self.assertEqual(y["difference"], 2.0)

    def test_flux(self):
        x = c.packet("L", 6)
        t = c.branch(x, 6)
        self.assertEqual(len(t["spin"]), 2)
        for row in t["spin"]:
            self.assertAlmostEqual(sum(row["groups"].values()), 1.0, places=9)
            self.assertAlmostEqual(
                row["groups"]["2p"], row["minus"] + row["plus"], places=12
            )
