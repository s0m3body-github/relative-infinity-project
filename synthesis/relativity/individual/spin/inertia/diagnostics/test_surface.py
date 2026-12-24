"""Regression controls for passing spin to the original ellc code."""
import unittest
import numpy as np
from . import surface as d


class Surface(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g=d.r.fits.model()

    def test_explicit_replay_and_order(self):
        g=self.g
        args=(.216,.083,85.6,1.94,"g","roche",512,"sparse",.36)
        original=g.templates(*args)[0][0]
        wrapper=g.templates
        def get(a,b):
            with d.surface(g,(a,b)):
                return g.templates(*args)[0][0]
        sync=get(100,100)
        one=get(95,100)
        both=get(95,95)
        np.testing.assert_array_equal(original,sync)
        self.assertGreater(float(np.max(abs(one-sync))),1.e-10)
        d.template.cache_clear()
        np.testing.assert_array_equal(get(95,95),both)
        np.testing.assert_array_equal(get(95,100),one)
        np.testing.assert_array_equal(get(100,100),sync)
        self.assertIs(g.templates,wrapper)

    def test_sphere_without_gravity_darkening(self):
        args=(.216,.083,85.6,1.94,"r","sphere",512,"sparse",0.)
        with d.surface(self.g,(100,100)):
            old=self.g.templates(*args)
        with d.surface(self.g,(95,95)):
            new=self.g.templates(*args)
        for a,b in zip(old,new):
            np.testing.assert_allclose(a[0],b[0],atol=1.e-11,rtol=0)

    def test_signed_harmonic(self):
        x=np.arange(128)/128
        self.assertAlmostEqual(d.harmonic(1-.017*np.cos(4*np.pi*x)), -.017)
        self.assertAlmostEqual(d.harmonic(np.sin(4*np.pi*x)),0.)
