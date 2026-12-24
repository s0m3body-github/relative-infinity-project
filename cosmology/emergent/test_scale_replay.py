"""Controls for the rotating frame and matched emission intervals."""
import unittest
import numpy as np
from . import scale_replay as r


class Replay(unittest.TestCase):
    def test_source_time_rounding(self):
        x = dict(times=[0.,8.,16.],values=[0.,6.,12.])
        y = dict(times=[0.,8.+2.e-13,16.],values=[0.,2.,4.])
        dt,bound = r.timing(x,y,1)
        self.assertGreater(dt,0.)
        self.assertLess(bound,1.e-6)
        self.assertGreater(bound,1.e-7)
        with self.assertRaises(ValueError):
            r.timing(x,dict(y,times=[0.,8.001,16.]),1)
        with self.assertRaises(ValueError):
            r.timing(x,dict(y,times=[0.,8.]),1)

    def test_constant(self):
        with self.assertRaises(AssertionError):
            r.trace(.6,8,24,16,96,1,.5,4,0)
        z = r.trace(.6,8,32,16,96,1,.5,4,0)
        self.assertLess(float(abs(z["phase"]-np.arange(129)*.25*.9*np.cos(.6)).max()),1.e-9)
        self.assertLess(z["charge"],1.e-9)

    def test_original_station(self):
        z = r.trace(.6,8,24,12,96,1,.5,4,1)
        u = r.trace(.6,8,24,12,96,2,.5,4,1)
        self.assertLess(abs(z["phase"]-u["phase"]).max(),1.e-6)
        np.testing.assert_array_equal(z["ref"],u["ref"])

    def test_cubic(self):
        for v in (0.,.2,.6,1.):
            self.assertAlmostEqual(r.cubic(-1.,0.,1.,8.,v),v**3,places=14)

    def test_signs(self):
        x = r.compare([0.,-1.,2.],[0.,1.,2.])
        self.assertEqual(x["reversed"],[1])
