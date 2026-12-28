from fractions import Fraction as F
import unittest

from .reset import B, strategy
from .stop import Experiment


class Stop(unittest.TestCase):
    def test_deadline(self):
        for h in (12,15,17):
            self.assertEqual(Experiment(h,"full").optimize(6,True),B**h)

    def test_pair(self):
        for mode in ("full","hit","life"):
            study = Experiment(20,mode)
            pair = strategy(18,mode,True)
            self.assertEqual(study.optimize(2,False),pair["value"])
            self.assertEqual(study.operate(2,False)["replay"],pair["replay"])
            self.assertEqual(study.optimize(2,True),pair["value"])

    def test_charge(self):
        z = Experiment(18,"full")
        self.assertEqual(z.optimize(2,True),B**18)
        self.assertGreater(z.optimize(3,True),B**18)
        self.assertEqual(z.operate(3,True)["value"],z.optimize(3,True))
