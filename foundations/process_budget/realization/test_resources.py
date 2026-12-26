from unittest import TestCase
from . import resources as r


class Resources(TestCase):
    def test_sine(self):
        for L in (1, 3, 10, 30):
            row = r.sine(6*L,L)
            self.assertAlmostEqual(row["mean"],2*L,places=10)
            self.assertGreater(row["depletion"],0)
            self.assertFalse(row["flags"])
        with self.assertRaises(ValueError):
            r.sine(18,10)

    def test_common_scale(self):
        self.assertAlmostEqual(r.circulation(False),0)
        self.assertGreater(abs(r.circulation(True)),.01)
        self.assertEqual(r.rates(1.,1.,0.), (1.,2.))
        self.assertEqual(r.rates(1.,2.,.25), (1.5,2.25))
