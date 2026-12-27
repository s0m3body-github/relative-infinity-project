"""Preserve equality on public bits and its limitations on other ports."""
from fractions import Fraction as F
import unittest
import numpy as np
from . import choice as c


class Regulated(unittest.TestCase):
    def test_closed_initial_gate(self):
        histogram = c.law(0, [[.25, .25], [.25, .25]])
        self.assertEqual(len(histogram), 4096)
        self.assertEqual(histogram[0], 1.)
        self.assertEqual(np.count_nonzero(histogram[1:]), 0)

    def test_alternation(self):
        for start in range(2):
            target = c.target(1, start)
            cell = c.react(target, c.TAPES)
            self.assertTrue(np.all(cell["error"] == (cell["action"] ^ target)))
            self.assertEqual(c.errors(target, F(1, 2)), c.mean_errors(cell["action"], target))
        self.assertEqual(c.errors(c.target(0, 0), F(1, 2)), [F(0)]*12)

    def test_phase_and_population(self):
        for m, q in enumerate((0., .25, .5, .75, 1.)):
            for cut in (False, True):
                pair = c.pair(m, cut)
                self.assertAlmostEqual(pair["odd"], .5 if cut else q)
                for w in pair["left"]+pair["right"]:
                    self.assertAlmostEqual(w, .5)
        r = c.phase_case(3, 0, 1)
        self.assertFalse(r["flags"])
        self.assertGreater(r["dephasing_tv"], 0.)

    def test_replay(self):
        r = c.case(1, 1)
        self.assertFalse(r["flags"])
        self.assertGreater(r["donor_tv"], 0.)
        self.assertGreater(max(r["post_replay"]), 0)
        self.assertGreater(max(r["persistent"]), 0)
        self.assertEqual(c.case(0, 0)["donor_tv"], 0.)
