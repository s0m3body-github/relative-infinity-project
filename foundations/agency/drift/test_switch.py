from fractions import Fraction as F
import unittest

from .switch import final
from .body import Life


class Switch(unittest.TestCase):
    def test_blind(self):
        life = Life((8,0,6,7),0,0)
        z = final(life,(8,8),2)
        self.assertEqual(z["live"],z["last"])
        self.assertEqual(z["last"],z["cut"])

    def test_observed_row(self):
        z = final(Life((8,6,6,7),1,0),(8,8),3)
        self.assertEqual(z["live"],F(7960703151,34359738368))
        self.assertLessEqual(z["cut"],z["live"])
        self.assertLessEqual(z["last"],F(8151818812365,35184372088832))
