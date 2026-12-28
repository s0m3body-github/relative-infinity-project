"""Calibrated Markov cells and the reserved first decisions."""
import unittest
import numpy as np
from . import reserves as r


class Reserves(unittest.TestCase):
    def test_timing_and_failure(self):
        # If paying empties the reserve, an incoming pulse cannot restart it.
        self.assertFalse(r.survive((1, 3), 1, 0, 0, 0))
        self.assertTrue(r.survive((2, 3), 1, 0, 0, 0))
        self.assertFalse(r.survive((2, 3), 1, 0, 2, 0))
        self.assertTrue(r.survive((5, 3), 1, 1, 0, 1))
        self.assertFalse(r.survive((5, 3), 1, 0, 0, 1))

    def test_oracle(self):
        self.assertEqual(r.true_value((2,3),0,0), .25)
        self.assertEqual(r.true_value((2,3),1,0), .1875)
        self.assertEqual(r.true_value((5,3),1,1), .75)
        self.assertEqual(r.true_value((5,3),0,1), 1.)
        self.assertEqual(r.true_value((5,3),1,0), .25)

    def test_balance(self):
        for state in r.STATES:
            for paid in (0,1):
                for pulse in (0,1):
                    for loss in (0,2):
                        for age in (0,1):
                            self.assertEqual(r.survive(state,paid,pulse,loss,age),
                                             r.separate(state,paid,pulse,loss,age))

    def test_calibration(self):
        for seed in range(8):
            apparatus = r.apparatus(128,seed)
            for side in range(2):
                channels = apparatus.routes[side]
                self.assertTrue(np.all(channels[0] == [.5,.5]))
                self.assertEqual(channels[1,side ^ apparatus.code],1.)
            self.assertTrue(np.all(apparatus.routes[2] == .5))
