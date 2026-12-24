"""Tests for sector coverage, transverse signs and the two different readouts."""
import unittest
import numpy as np


class Protocol(unittest.TestCase):
    def test_collection(self):
        from . import study as s
        sample=np.arange(1,11)
        self.assertAlmostEqual(s.read("forward",sample),1.)
        self.assertAlmostEqual(s.read("forward",np.r_[sample[:6],999,999,999,999]),1.)
        self.assertAlmostEqual(s.read("5",[.1,1.4]),.7)
        with self.assertRaises(ValueError):
            s.read("5",[.3])
        self.assertEqual(len(s.side_scores(sample*0.)),10)
        self.assertLess(s.side_scores(sample*0.)[0]["signed"]*s.side_scores(sample*0.)[4]["signed"],0.)
        for level in s.TIERS:
            ks = s.points(level)
            self.assertAlmostEqual(ks[:,0].sum(),0.,places=10)
            self.assertAlmostEqual(ks[:,1].sum(),0.,places=10)
            self.assertEqual(len(set(map(tuple,ks))),len(ks))
            self.assertEqual(len(ks)%s.WIDTH,0)
        self.assertAlmostEqual(s.read("sliding",sample[:6]),1.)
