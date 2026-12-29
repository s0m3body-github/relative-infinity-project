from fractions import Fraction as F
import unittest

from ..calibration.reset import B
from ..reliance.channel import CORRECT
from .route import experiment, fidelity, relay, table


class HiddenCause(unittest.TestCase):
    def test_matched_instrument(self):
        for u in (F(0), F(3, 4), F(499, 500), F(1)):
            for mode in ("full", "hit", "life", "mute"):
                for sense in (0, 1):
                    for step in (1, 2):
                        pairs = table(mode, u, step, sense)
                        self.assertEqual(pairs, table(mode, u, step, sense, True))
                        self.assertEqual(sum(sum(row) for row in pairs.values()), 2)
                        self.assertEqual(all(r[:2] == r[2:] for r in pairs.values()),
                                         step == 1 or mode == "mute" or u in (0, 1))

    def test_repair(self):
        for u in (F(0), F(2, 3), F(1)):
            for fault in ("I", "E"):
                for protect in ("I", "E"):
                    value = CORRECT if fault == protect else F(1, 2)+(CORRECT-F(1, 2))*u*u
                    self.assertEqual(fidelity(u, fault, protect), value)
                    self.assertEqual(relay(u, fault, protect), value)

    def test_hidden(self):
        x = experiment("full", F(499, 500), 18, F(1, 2))
        self.assertEqual(x["bare"]["adapt"], x["bare"]["near"])
        self.assertGreater(x["bare"]["near"], B**21*CORRECT)
        self.assertGreater(x["sleeve"]["adapt"], x["sleeve"]["fixed"])
        self.assertGreater(x["sleeve"]["adapt"], x["sleeve"]["blind"])
        self.assertEqual(x["fault_accuracy"][0], F(1, 2))
        self.assertGreater(x["fault_accuracy"][1], F(1, 2))
        self.assertEqual(x["release"]["adapt"], x["release"]["near"])

    def test_uninformative(self):
        for mode, u in (("life", F(1)), ("mute", F(7, 8)), ("full", F(0))):
            x = experiment(mode, u, 15, F(1, 2))
            self.assertEqual(x["sleeve"]["adapt"], x["sleeve"]["blind"])
            self.assertEqual(x["bare"]["adapt"], B**18*CORRECT)
