"""The fixed decoder receives the current trace, with no labels or previous records."""
import unittest
import numpy as np
from . import transfer as t


class Transfer(unittest.TestCase):
    def test_strict(self):
        bank = {"p":np.zeros((2,33,2)),"n":np.full((2,33,2),1.)}
        y = np.zeros((33,2))
        d = t.decode(bank,y)
        self.assertEqual(t.grade(d,"p",.5)["score"],[0,1])
        self.assertEqual(t.grade(d,"n",.49)["score"],[0,0])
        self.assertEqual(t.grade(d,"p",.49)["score"],[1,1])
        self.assertEqual(t.decode(bank,y+.5)["choice"],"p")

    def test_training(self):
        b = t.bank()
        for i in range(1,4):
            for s in ("p","n"):
                self.assertEqual(b[i][s].shape,(2**i,33,2))
