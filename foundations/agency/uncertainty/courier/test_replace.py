from fractions import Fraction as F
from unittest import TestCase
from . import replace as r


class Intervention(TestCase):
    def test_in_transit(self):
        results = r.evaluate_cell(4,F(151,224))
        outcome = results["successful"]["+I"]
        self.assertEqual(outcome["lap"],6)
        self.assertAlmostEqual(outcome["baseline"],1.)
        self.assertAlmostEqual(outcome["discard"],.5)
        self.assertAlmostEqual(outcome["unread"],1.)
        self.assertLess(results["worst"],1e-10)
