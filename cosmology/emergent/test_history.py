"""Event-window controls and the geometry of the periodic separation."""
import unittest
import numpy as np
from . import history as h,carrier as c


class History(unittest.TestCase):
    def test_constant_clock(self):
        t = np.arange(0.,260.25,.25)
        x = h.windows(t,np.array([.77*t,.45*t]))
        self.assertAlmostEqual(x["min"],x["max"])
        self.assertEqual(x["rising"],0)
        self.assertEqual(x["falling"],0)
        self.assertEqual(x["bending_up"],0)
        self.assertAlmostEqual(x["drift"],0.)

    def test_clock_reversal(self):
        t = np.arange(0.,600.25,.25)
        phase = np.array([t+.01*t*t/600,.9*t])
        self.assertGreater(h.windows(t,phase)["rising"],0)
        with self.assertRaises(ValueError):
            h.windows(t,-phase)

    def test_ring_centres(self):
        s = c.initial(24,"base","rest",0.,.5)
        for pos in (-18,-6,0,9,23):
            wave = np.roll(s.z[0],pos*s.n,axis=1)
            centre,q = h.locate(wave,np.exp(2j*np.pi*s.x/c.LENGTH))
            self.assertAlmostEqual(centre,pos)
            self.assertGreater(q,.9)

    def test_matching_history(self):
        key = "base_low_0_mid_24"
        first = h.previous(key)
        self.assertGreater(first["values"][0],0.)
        self.assertLess(first["values"][5],0.)
        self.assertLess(h.previous("base_rest_0_mid_24")["values"][0],0.)
