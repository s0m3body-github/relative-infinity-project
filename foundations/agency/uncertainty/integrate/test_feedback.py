"""Frozen checks for calibration and a local return request."""
from fractions import Fraction as F
import unittest
from . import feedback as f


class TestFeedback(unittest.TestCase):
    def test_return(self):
        word = (2,0,0,0)
        ports = f.prepare(word)
        self.assertEqual(f.follow(ports,1)[:2],(1,3))
        self.assertEqual(f.follow(ports,0)[:2],(0,0))
        self.assertEqual(f.follow(ports,1,2)[:2],(1,3))
        self.assertEqual(f.follow(ports,1,1,3)[:2],(0,1))
        self.assertEqual(f.follow(f.prepare((1,1,1,1)),0)[:2],(1,0))
        self.assertEqual(f.follow(f.prepare((0,2,1,0)),1)[:2],(0,2))

    def test_train(self):
        self.assertEqual(f.calibrate((0,0,0)),1)
        self.assertEqual(f.calibrate((0,1,0)),0)
        for k in (1,4,8):
            row = f.policy(k)
            self.assertGreater(row["trained"],max(row["always"],row["never"]))
            self.assertLessEqual(row["redraw"],row["always"])

    def test_flip(self):
        self.assertGreater(f.gain(F(0)),0)
        self.assertLess(f.gain(F(1,2)),0)
