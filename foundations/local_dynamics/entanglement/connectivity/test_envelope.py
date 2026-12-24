"""Check the profile against a known overlap and the published disjoint pair."""
import unittest
import numpy as np


class Envelope(unittest.TestCase):
    def test_exact_width(self):
        from .envelope import width
        self.assertAlmostEqual(width(np.array([[.2,.8]]),np.array([.1,.2]))[0],2.)
        self.assertAlmostEqual(width(np.array([[.6,1.4]]),np.array([.2,.1]))[0],4.)
        self.assertAlmostEqual(width(np.array([[.4,.4]]),np.array([.1,.2]))[0],0.)

    def test_original_bounds(self):
        from .envelope import run
        row = run("plus","0","0",reps=32)
        self.assertEqual(row["cuts"],[14,11])
        self.assertAlmostEqual(row["intersection"][0],.98054822,places=7)
        self.assertAlmostEqual(row["intersection"][1],.97983331,places=7)
        self.assertGreater(row["required_width"],2.)
