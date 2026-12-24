"""Calibrate evolution, carrier sign, path fit and resolved peak windows independently."""
import unittest
import numpy as np
from . import outgoing as o


class Outgoing(unittest.TestCase):
    def test_local_integrals(self):
        for sep in (10,12,16):
            ref = None
            x = o.g.m.grid(16,45)
            for phase in (0,3,16):
                z = o.start(x,16,sep,phase)
                for e in o.LAWS:
                    if e=="linear":
                        continue
                    density = o.g.densities(z,16,float(e))
                    if ref is None:
                        ref = density
                    for k in density:
                        np.testing.assert_allclose(density[k],ref[k],atol=2.e-12)
                self.assertAlmostEqual(ref["Q"].sum()/16,2.4)

    def test_compiled(self):
        n = 16
        x = o.g.m.grid(n,40)
        for e in o.LAWS:
            z = o.start(x,n,12,5)
            native = z.copy()
            exact = o.g.m.stepper(n,0.,strength=0.) if e=="linear" else o.g.stepper(n,float(e))
            for _ in range(8*n):
                z = exact(z)
            o.advance(native,n,e,8*n,len(x)//2)
            np.testing.assert_allclose(z,native,atol=3.e-12)

    def test_moving_reference(self):
        for e in (0.,.5,1.):
            for s in (-.22,.22,0.):
                x = o.g.m.grid(32,140)
                a = .59
                v = s/np.hypot(1.,s)
                trace = []
                for t in range(136,201):
                    z = o.g.wave(x-v*t,a,s,e)*np.exp(-1j*np.cos(a)*t/np.hypot(1.,s))
                    trace.append(o.peaks(x,z,32))
                k = "right" if s>0 else ("left" if s<0 else "centre")
                hit = o.follow(x,z,32,str(e),o.fields(z,32,str(e)),trace,k)
                self.assertLess(abs(hit["velocity"]-v),.0001)
                self.assertLess(abs(hit["mass"]-o.g.rest(a,e)["E"]),.0001)
                self.assertLess(abs(hit["rest_rate"]-np.cos(a)),.0001)
                self.assertLess(abs(hit["width_slope"]),.0001)
                self.assertGreater(hit["overlap"],.9999)

    def test_reversal(self):
        n = 16
        x = o.g.m.grid(n,80)
        for law in o.LAWS:
            z = o.start(x,n,12,13)
            f = z.copy()
            o.advance(f,n,law,n*24,len(x)//2)
            f = np.ascontiguousarray(f[::-1].conj())
            o.advance(f,n,law,n*24,len(x)//2)
            np.testing.assert_allclose(z,f[::-1].conj(),atol=2.e-11)
