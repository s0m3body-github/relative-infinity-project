from unittest import TestCase
from math import sqrt
from .mark import experiment,minimum,optimize,scan


class LateTags(TestCase):
    def test_nonobserving(self):
        for label in ("new","bypass","replay"):
            self.assertAlmostEqual(experiment(label)["tagged"],0)
        for label in ("live","common","leak_both"):
            self.assertAlmostEqual(experiment(label)["tagged"],sqrt(8))

    def test_coverage(self):
        self.assertAlmostEqual(minimum(2),.5)
        self.assertAlmostEqual(minimum(sqrt(8)),1)
        self.assertEqual(optimize(0,0)["D"],0)
        self.assertAlmostEqual(optimize(10,10)["quantum"],sqrt(8))

    def test_fault(self):
        self.assertFalse(scan(4)["flags"])
        self.assertAlmostEqual(experiment("common",1.)["tagged"],0)
