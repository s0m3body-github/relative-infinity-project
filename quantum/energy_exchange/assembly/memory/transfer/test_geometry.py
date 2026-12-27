"""Check a rational partition against simple cones and a direct integral."""
from fractions import Fraction as F
import unittest
from . import geometry as g, passage as p


class Geometry(unittest.TestCase):
    def test_slices(self):
        self.assertEqual(g.cone([])[0], 1)
        self.assertEqual(g.cone([(1, -3, 0, 0)])[0], F(1, 4))
        self.assertEqual(g.cone([(1, -1, 0, 0), (0, 1, -1, 0)])[0], F(1, 6))
        self.assertEqual(g.cone([(-1, -1, 0, 0)])[0], 0)
        self.assertEqual(g.cone([(1, -1, -1, -1), (0, 0, -3, 1)])[0], F(1, 32))

    def test_analytic(self):
        v = (2, 1, 4, 3, 0)
        mass = dict((g.rename(e, (0, 1)), w) for e, w, _ in g.regions(v))
        self.assertEqual(mass[p.PATH], F(1, 32))
        self.assertEqual(sum(mass.values()), 1)

    def test_calibration(self):
        self.assertEqual(len(g.actions()), 4)
        for act in g.actions().values():
            self.assertEqual(g.move((1, 1, 1), p.TRI, act), (0, 0, 1))

    def test_reflection(self):
        x = (0, 7, 8, 9, 13)
        v = (2, 1, 4, 3, 0)
        for direction in (1, -1):
            e = p.events([direction*r for r in x], [direction*r+5 for r in v])
            self.assertEqual(g.rename(e, (0, 1)), p.PATH)

    def test_actual_law(self):
        for turn in (p.PATH, p.PATH[::-1], p.PATH[:3]):
            for word in ("XXXII", "XXXXX"):
                expected = p.push(word, turn)[1]
                self.assertEqual(g.move(tuple("IXZY".index(x) for x in word), turn, g.OWN),
                                 tuple("IXZY".index(x) for x in expected))
