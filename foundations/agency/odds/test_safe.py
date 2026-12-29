from fractions import Fraction as F
import unittest
from .safe import protect, coupled
from .prior import BLIND


class Safety(unittest.TestCase):
    def test_exact_zero_slack(self):
        for n in (0,1,2):
            for loss in (False,True):
                result = protect(n,loss)
                self.assertIsInstance(result["certificate"], F)
                self.assertEqual(result["certificate"], result["d"])

    def test_return(self):
        for loss in (False,True):
            self.assertEqual(protect(0,loss)["d"], 0)
            z = protect(1,loss)
            self.assertEqual(z["d"], F(1,39))
            self.assertGreater(z["extreme"], BLIND)
            self.assertFalse(z["flags"])

    def test_unrelated(self):
        for prior in (F(0),F(1,4),BLIND,F(1)):
            self.assertEqual(coupled(F(1,4), F(1,4), prior, prior**2), BLIND)
