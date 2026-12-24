"""Reversal must be diagnosable without changing any clock thresholds."""
import unittest
import numpy as np
from . import carrier as c
from . import turn as t


class Turning(unittest.TestCase):
    def test_energy_once(self):
        s = t.initial(24,48,"pair",.03)
        before = t.energy(s,c.OMEGA)
        self.assertAlmostEqual(sum(before),sum(c.energy(s)[:2]),places=11)
        self.assertLess(before[1],0.)
        self.assertGreater(before[2],0.)
        self.assertIsNone(t.energy(t.initial(24,48,"passive",0.),c.OMEGA))

    def test_oscillator(self):
        for factor in (0.,.75,1.5):
            s = t.initial(24,48,"passive",0.)
            w = factor*c.OMEGA
            t.advance(s,s.n*4,w)
            self.assertLess(np.max(abs(s.phi+.1*np.cos(4*w))),1.e-9)
            t.advance(s,-s.n*4,w)
            np.testing.assert_allclose(s.phi,-.1,atol=1.e-12,rtol=0.)
            np.testing.assert_allclose(s.pi,0.,atol=1.e-12,rtol=0.)

    def test_tiled(self):
        s = t.initial(24,48,"pair",0.)
        b = t.initial(24,96,"tile",0.)
        c.advance(s,6)
        t.advance(b,6,c.OMEGA)
        indices = np.arange(len(s.x))+len(s.x)//2
        np.testing.assert_allclose(s.z,b.z[:,:,indices],rtol=0.,atol=1.e-13)
        np.testing.assert_allclose(s.phi,b.phi[indices],rtol=0.,atol=1.e-13)

    def test_equal_frequency_endpoints(self):
        x = np.arange(0.,384.25,.25)
        cycles = .125*x+.1*np.sin(np.pi*x/192.)
        row = t.echoes(x,cycles)
        self.assertEqual(row["first_fall"],0)
        self.assertAlmostEqual(row["radar"][0],6.05)
        flat = t.echoes(x,.125*x)
        self.assertIsNone(flat["first_fall"])
        self.assertLess(max(abs(v-6) for v in flat["radar"]),1.e-12)
