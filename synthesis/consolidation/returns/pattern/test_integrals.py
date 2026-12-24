"""Regressions for the paper's extra invariant and a scalar interaction at fixed symmetry."""
import unittest
import numpy as np
from . import integrals as g


class Integrals(unittest.TestCase):
    def test_soliton_continuum(self):
        x = g.m.grid(36,74)
        for e in (0.,.125,.5,1.):
            for a in (.37,.60,.61,.85):
                for s in (0.,-.4,.4):
                    z = g.wave(x,a,s,e)
                    r = g.account(z,36,e)
                    before = g.rest(a,e)
                    self.assertAlmostEqual(r["Q"],before["Q"],places=7)
                    self.assertAlmostEqual(r["P"],s*before["E"],places=6)
                    self.assertAlmostEqual(r["E"],np.hypot(1.,s)*before["E"],places=6)
                    self.assertAlmostEqual(g.angle(r["Q"],e),a,places=7)
                    if e==0.:
                        np.testing.assert_allclose(z,g.m.profile(x,a,s,0.),atol=1.e-12)

    def test_separated(self):
        x = g.m.grid(24,56)
        for sep in (14,21):
            start = g.packets(x,24,sep,0)
            ref = g.account(start,24,0.)
            for phase in (1,4,8,15):
                z = g.packets(x,24,sep,phase)
                for e in (0.,.5,1.):
                    values = g.account(z,24,e)
                    for key in ("Q","P","E","K"):
                        self.assertAlmostEqual(values[key],ref[key],places=10)
                self.assertAlmostEqual(ref["Q"],2.4,places=9)
                self.assertAlmostEqual(ref["P"],0.,places=10)
                self.assertLess(g.m.overlap(z,start),.995)

    def test_higher_integral(self):
        for e in (0.,1.):
            errors = []
            for n in (16,32):
                x = g.m.grid(n,28)
                z,_ = g.i.prepare(x,n,"equal2.8")
                step = g.stepper(n,e)
                initial = g.account(z,n,e)
                for _ in range(6*n):
                    z = step(z)
                final = g.account(z,n,e)
                self.assertLess(abs(initial["E"]-final["E"]),.001)
                self.assertLess(abs(initial["Q"]-final["Q"]),1.e-10)
                errors.append(abs(final["K"]-initial["K"]))
            if e==0:
                self.assertLess(errors[-1],.001)
                self.assertLess(errors[-1],errors[0]/3.)
            else:
                self.assertGreater(errors[-1],.001)
                self.assertLess(abs(errors[0]-errors[1]),.1*errors[-1])

    def test_reversal(self):
        x = g.m.grid(20,40)
        z = g.packets(x,20,14,3)
        for e in (0.,.125,.5,1.):
            one = g.stepper(20,e)
            np.testing.assert_allclose(one(one(z)[::-1].conj())[::-1].conj(),z,atol=1.e-13)
