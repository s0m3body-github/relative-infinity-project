"""Spectral calibration includes both velocity signs and the stationary limit."""
import unittest
import numpy as np
from . import moving_zeros as f


class MovingZeros(unittest.TestCase):
    def test_exact(self):
        for a,b in ((.37,-.21),(.6,.0),(.5,.32)):
            def z(t):
                return f.o.g.m.profile(np.array([t]),a,np.sinh(b),0.)[:,0]
            key = np.array([a+1j*b,a+.01+1j*b])
            values = f.transmit(z,54,key,2.e-10)
            self.assertLess(abs(values[0]),2.e-7)
            self.assertGreater(abs(values[1]),.001)

    def test_packets(self):
        for j in (0,8,16):
            z = f.source(12,j)
            x = f.o.g.m.grid(64,22)
            pos = x[::16]
            np.testing.assert_allclose(np.array([z(r) for r in pos]).T,
                f.o.start(x,64,12,j)[:,::16],atol=1.e-11)
            y = f.transmit(z,16,np.array([.22+.12j,.22-.12j,.22]),1.e-9)
            self.assertLess(abs(y[0]-y[1].conjugate()),1.e-7)
            self.assertLess(abs(y[2].imag),1.e-7)
