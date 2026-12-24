"""Signed recovery, shape-free tracking and explicit detector rejection."""
import unittest
import numpy as np
from . import receivers as m
from . import blind


class Receivers(unittest.TestCase):
    def test_two_signs(self):
        times = np.arange(400,801)
        r = -.007+.103j
        a = np.array([.1+.4j,.34-.16j,-.3-.1j,.18-.11j])
        b = r*m.partner(a)
        y = np.outer(np.exp(-.95713j*times),a)+np.outer(np.exp(.95713j*times),b)
        row = m.tones(y,times,r)
        self.assertAlmostEqual(row["positive"],.95713,places=7)
        self.assertAlmostEqual(row["negative"],-.95713,places=7)
        self.assertAlmostEqual(row["ratio"],abs(r),places=7)
        self.assertLess(row["locked_error"],1.e-6)
        self.assertGreater(m.tones(y,times,-r)["locked_error"],1.98)
        single = m.tones(np.outer(np.exp(-.91j*times),a),times,0j)
        self.assertLess(single["ratio"],1.e-6)

    def test_tracking(self):
        x = np.arange(-660.,660.01,.25)
        times = np.arange(1200,1601)
        def fields(t):
            width = 4.
            c = sum(np.exp(-.5*((x-s*t)/width)**2) for s in (-.187,.187))
            return np.array([c,c])*.2*np.exp(-.939j*t)
        series = np.array([fields(t) for t in times])
        frames = [blind.snapshot(x,y,4) for y in series[::10]]
        row = blind.detect(frames,series,x)
        self.assertEqual(len(row["found"]),2)
        for k,r in zip((-.187,.187),row["found"],strict=True):
            self.assertAlmostEqual(k,r["velocity"],places=5)
            self.assertAlmostEqual(.939,r["centre_rate"],places=6)
        frames[6] = []
        self.assertFalse(blind.detect(frames,series,x)["found"])
        frames = [blind.snapshot(x,.06*y,4) for y in series[::10]]
        self.assertFalse(blind.detect(frames,series,x)["found"])

    def test_domain_and_spinor(self):
        r = m.o.start(m.o.g.m.grid(16,60),16,12,16)
        p = m.array(r,16,np.array([-12.,0.,12.]))
        np.testing.assert_allclose(p,r[:,[48*16,60*16,72*16]].reshape(-1))
        self.assertAlmostEqual(np.linalg.norm(m.partner(p)),np.linalg.norm(p))
        self.assertLess(abs(p[0]-p[2]),1.e-12)
