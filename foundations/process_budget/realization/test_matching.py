from unittest import TestCase
import numpy as np
from . import matching as m


class Matching(TestCase):
    def test_components(self):
        self.assertEqual(len(m.groups(1,"cut")),3)
        self.assertEqual(len(m.groups(3,"cut")),2)
        self.assertFalse(m.groups(3,"pin"))
        self.assertEqual(len(m.groups(3,"unequal")),1)

    def test_wrong_angle(self):
        a = m.distances(np.eye(2))
        self.assertEqual(a["diagonal"],0.)
        self.assertGreater(a["distance"],1.)
        self.assertEqual(a["worst"],1.)

    def test_underdetermined(self):
        rows = np.array([[.9,.1],[.9,.1]])
        with self.assertRaises(ValueError):
            m.solve(rows)

    def test_real_input(self):
        row = m.trial(3,"internal")
        self.assertLess(row["graphs"]["locked"]["worst"],1e-6)
        self.assertGreater(row["graphs"]["frozen"]["worst"],.01)
        self.assertGreaterEqual(row["unconstrained"],1)
