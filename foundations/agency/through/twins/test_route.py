from unittest import TestCase
from math import sqrt
from .route import episode,pair,check,twins


class Wires(TestCase):
    def test_alarm(self):
        for mode in ("common","new","live","bypass","ordered"):
            row = episode(mode,3,14,.5)
            self.assertAlmostEqual(row["score"],sqrt(8))
            self.assertEqual(row["task"],1)
        self.assertAlmostEqual(episode("common",3,14,.5)["one"],0)
        self.assertAlmostEqual(episode("new",3,14,.5)["joint"],0)
        self.assertGreater(episode("common",3,14,.5)["joint"],.5)

    def test_speed(self):
        self.assertEqual(episode("leak",3,8,.5)["score"],2)
        self.assertEqual(episode("leak",3,6,.5)["score"],4)

    def test_quantum(self):
        for x in range(2):
            for y in range(2):
                self.assertAlmostEqual(sum(pair(x,y).values()),1)
        self.assertFalse(check(2,8)["flags"])

    def test_dual(self):
        for i in range(5):
            self.assertFalse(twins(i,4)["flags"])
