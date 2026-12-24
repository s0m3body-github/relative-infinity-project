import unittest

import numpy as np


class EchoTest(unittest.TestCase):
    def test_frequency_limit(self):
        from . import echo as e
        for i in (0,1):
            g,h,x = e.parameters(i,0)[0,:3]
            k,l,det,m = e.waveguide(i,g,h,x)
            a = np.sqrt(k)*(1+m)/(k+l+1j*det+k*m)
            reflected = m-np.sqrt(k)*(1+m)*a
            np.testing.assert_allclose(reflected/m,1-g/h,atol=1.e-12)

    def test_flight_and_conservation(self):
        from . import echo as e
        x = np.zeros(540)
        x[17:110] = .2
        k = np.array([0.,65.,120.])
        for frac in [0.,.25,.5]:
            # Bare mirror returns nothing before the flight. Its current dies after the drive.
            y,err = e.filter_wave(x,10,frac,0,0.,0.,0.,1.,k)
            self.assertFalse(y[:27].any())
            self.assertGreater(abs(y[27,0]),0.)
            self.assertLess(err,1.e-10)
            y,err = e.filter_wave(x,10,frac,1,125.,21.,-23.,1j,k)
            self.assertLess(err,1.e-10)
            self.assertGreater(np.max(abs(y[:,0]-y[:,1])),1.e-6)
            self.assertFalse(y[:17].any())

    def test_refinement(self):
        from . import echo as e
        r = e.packet(0,small=True)
        self.assertLess(r["change_ns"],.04)
        self.assertLess(r["balance"],1.e-8)
        self.assertEqual(len(r["rows"]),2)
        with self.assertRaises(ValueError):
            e.reduce([])
