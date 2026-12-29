from unittest import TestCase
from math import sqrt
from .sectors import available, extremes, sequence, envelope, flag_trial


class States(TestCase):
    def test_capacity(self):
        for extra,low in enumerate((.5,.25,0,0,0)):
            data = [available(f) for f in extremes(extra)]
            self.assertAlmostEqual(min(a for a,b in data),low)
            self.assertAlmostEqual(max(b for a,b in data),1-low)
            self.assertEqual((0,1) in data,extra==4)

    def test_spare(self):
        for s in (0,1):
            flags = [(0,s),(1,1-s)]
            row = flag_trial(flags,s)
            self.assertEqual(row["repeat"],0.)
            self.assertEqual(row["change"],s)
            self.assertAlmostEqual(row["probe"],1-2*s)
            self.assertAlmostEqual(row["score"],2*sqrt(2))

    def test_disc(self):
        low,high = envelope(0.,.01)
        self.assertAlmostEqual(low,.5-sqrt(.01*.99))
        self.assertAlmostEqual(high,1-low)
        self.assertFalse(sequence(8)["flags"])
