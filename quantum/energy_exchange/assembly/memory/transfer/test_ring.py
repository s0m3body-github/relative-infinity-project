"""Exact controls on the periodic world. No required success rate."""
from fractions import Fraction as F
import unittest
from . import ring as r


class Ring(unittest.TestCase):
    def test_partition(self):
        for v in ((1, 2, 3, 4), (5, 2, 1, 4)):
            self.assertEqual(sum(mass for mass, _ in r.chambers(v)), F(1))

    def test_timebase(self):
        v = (1, 3, 2, 4)
        for _, g in r.chambers(v):
            edges = r.route(v, g)
            self.assertEqual(len(edges), 10)
            self.assertEqual(edges, r.step(v, g))
            self.assertEqual(edges, r.route(tuple(z+6 for z in v), g))

    def test_bare_triangle(self):
        edges = ((1, 2), (1, 3), (2, 3))
        data = r.analyse(edges)
        self.assertEqual(data["sequence"][0], (1, "IIIX"))
        self.assertFalse(data["ever"])
        self.assertFalse(data["quantum"])

    def test_inverse(self):
        for v in ((1, 2, 4, 3), (4, 1, 2, 5)):
            g = next(r.chambers(v))[1]
            path = r.route(v, g)
            d = r.analyse(path)
            check = r.audit(path, d)
            self.assertLess(check["error"], 1e-10)
            self.assertEqual(check["classical_errors"], 0)
