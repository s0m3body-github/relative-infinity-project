"""Checks for the detector envelope and repeat contrasts."""
import itertools
import unittest
import numpy as np
from . import bounds as b


class Detector(unittest.TestCase):
    def test_exact_sector_and_velocity_sign(self):
        for h in b.HEIGHTS:
            z = b.phases(h, .38, [0., -.002, .002], 64, 2)
            self.assertAlmostEqual(13*(z[0,0]-z[1,0]), b.phase.arm_phases(h,64)[1], places=10)
            self.assertLess(z[0,1]-z[1,1], z[0,2]-z[1,2])
        self.assertLess(b.error(.38, 768, 4, .00003125), 1.e-6)

    def test_fractional_last_bin(self):
        a = np.array([-.17, .01, -.09, .11])
        p = np.array([.25,.25,.25,.25])
        lo = b.greedy(a,p, .375, 1)
        self.assertAlmostEqual(lo,np.angle(2*np.exp(-.17j)+np.exp(-.09j)))
        for w in itertools.product((0.,.5,1.),repeat=len(a)):
            if np.dot(p,w)>=.375:
                z = np.angle(np.dot(p*w,np.exp(1j*a)))
                self.assertGreaterEqual(z+1.e-12,lo)
                self.assertLessEqual(z-1.e-12,b.greedy(a,p,.375,-1))

    def test_counterrotating_weights(self):
        a = np.array([[.014,.016,.018],[.003,.002,.001]])
        e = b.Envelope(a,np.array([-.016,0.,.016]),1.e-8)
        central = 13*(a[0,1]-a[1,1])
        self.assertLessEqual(e.support(0)[0],central)
        self.assertGreaterEqual(e.support(0)[1],central)
        self.assertLess(e.positive(.2)[0],e.positive(.9)[0])
        self.assertGreater(e.complex_bound(.2)[1],e.complex_bound(.9)[1])
        self.assertLess(e.complex_bound(.7)[0], central)
        with self.assertRaises(ValueError):
            e.positive(0.)

    def test_repeat_is_independent_of_common_offset(self):
        hi = b.repeats(b.HEIGHTS[-1])
        self.assertEqual(len(hi["runs"]),2)
        self.assertGreater(hi["gap"],.046)
        self.assertLess(hi["gap"],.047)
        self.assertGreater(hi["independent_pull"],3.4)
        self.assertEqual(len(b.repeats(b.HEIGHTS[0])["runs"]),3)

    def test_conservative_direction_of_limit(self):
        row = b.limit(lambda p:[p,2-p], lambda x:x[0]>.4)
        self.assertLessEqual(row["possible_through"],.4)
        self.assertGreater(row["excluded_from"],.4)
        self.assertAlmostEqual(row["excluded_from"],.4,places=7)
