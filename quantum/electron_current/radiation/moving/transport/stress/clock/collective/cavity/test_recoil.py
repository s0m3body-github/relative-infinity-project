"""An autonomous kick and a correlated field are physically different preparations."""
import unittest
from . import recoil as r


class Support(unittest.TestCase):
    def test_equal_energies(self):
        for mode in ("prepared", "kick", "detuned", "oneway"):
            v = r.trial("local", "free", 1, mode, 8)
            self.assertFalse(v["flags"])
            self.assertLess(abs(v["initial"]-5e-5), 1e-14)
            self.assertLess(v["closure"], 1e-8)
            if mode == "oneway":
                self.assertGreater(v["defect"], 1e-8)
            else:
                self.assertLess(v["defect"], 1e-8)
            if mode == "kick":
                self.assertLess(v["precursor"], 1e-6)
                self.assertGreater(v["exterior"], 1e-3)
            if mode == "prepared":
                self.assertLess(v["leak"], .01)
                self.assertLess(v["sine_error"], .01)

    def test_two_modes(self):
        a = r.trial("internal", "shared", 0, "kick", 8)
        b = r.trial("internal", "shared", 0, "oneway", 8)
        self.assertAlmostEqual(a["launch"], b["launch"])
        self.assertNotEqual(a["last"], b["last"])
        self.assertTrue(0 < a["fraction"] < 1)
