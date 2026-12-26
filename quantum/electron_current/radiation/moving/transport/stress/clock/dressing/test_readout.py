"""The stored bit must resolve the signed interval without using a state label."""
import unittest
from . import readout as r


class Receiver(unittest.TestCase):
    def test_fringe_and_work(self):
        for mode in ("half", "frozen", "induced"):
            row = r.run(mode, "mid", 48, 4)
            self.assertGreater(row["fringe"], .95)
            self.assertLess(row["balance"], 1e-8)
            self.assertAlmostEqual(row["dressed"], row["prediction"]["beat"], delta=1e-5)
            self.assertAlmostEqual(row["sudden"], row["analytic"], delta=1e-5)

    def test_missing_readout(self):
        self.assertFalse(r.inactive()["flags"])

    def test_blind_phase(self):
        self.assertRaises(ValueError, r.receiver.phase, [1.]*4, [0.]*4)
