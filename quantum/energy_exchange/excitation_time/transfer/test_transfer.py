"""Prediction checks run by the scheduler on the pinned source."""
import unittest
import numpy as np


class NeutronTest(unittest.TestCase):
    def test_interference(self):
        from .neutron import pointer, ports
        x = np.array([0., .3, np.pi])
        plus, minus = ports(x, .35)
        np.testing.assert_allclose(plus+minus, 1.)
        self.assertTrue(np.all(plus >= 0))
        w = pointer(x, .35, 1.e-5)
        self.assertGreater(w[-1].real, 2)
        self.assertLess(w[1].imag, 0)
        np.testing.assert_allclose(w, 1/(1+np.sqrt(.35)*np.exp(1j*x)), atol=1e-8)
        np.testing.assert_allclose(pointer(x[:2], 1., 1.e-5).real, .5, atol=1e-9)

    def test_replay(self):
        from .neutron import records, counts
        self.assertEqual(len(records("Results_wv_real")), 4)
        self.assertEqual(len(records("Results_wv_imag")), 4)
        a,b = counts()
        self.assertEqual(len(a), 35)
        np.testing.assert_allclose(a[:,0], b[:,0], atol=1.e-6)
        self.assertGreater(a[17,1], b[17,1])


class MolecularTest(unittest.TestCase):
    def test_clock_convention(self):
        from .molecule import delay, published
        t = np.linspace(0, 5.29, 49)
        y = lambda s: np.cos(4*np.pi*(t-s)/2.645)
        self.assertAlmostEqual(delay(t, y(.065), y(.01), 2.645), 55.)
        self.assertAlmostEqual(delay(t, y(.01), y(.065), 2.645), -55.)
        data = published()
        self.assertAlmostEqual(data['R']['y'][0], 65.488194, places=4)
        self.assertAlmostEqual(data['S']['y'][0], -53.136515, places=4)
        self.assertTrue(all(v>0 for v in data['S']['err']))


class MicrowaveTest(unittest.TestCase):
    def test_saturated_limit(self):
        from .microwave import tones, RATES, field
        from .response import density
        rates = tones(RATES["2"],-138.1)
        t,x,y,ref = field(rates,.5,.001)
        exact = density(t,x,rates,1e-4)
        np.testing.assert_allclose(exact,ref.real,atol=2e-6)

    def test_shapes(self):
        from .response import printed_curves
        for i in [1,2]:
            series = printed_curves(i)
            self.assertEqual(len(series),5-i)
            for t,y in series:
                self.assertLess(t.min(),-.6)
                self.assertGreater(t.max(),.6)
                self.assertTrue(np.all(np.diff(t)>=-1.e-6))

    def test_control_power(self):
        from .microwave import tones, TAU, RATES
        # Main text marks the spectral zero at -139.4 dBm.
        self.assertAlmostEqual(tones(RATES["2"],-139.4)[3]/TAU,3.276,delta=.02)

    def test_exchange(self):
        from .microwave import propagate, response
        # Exact one-port balance with zero dissipation, side channel for loss.
        for rate in [(2.,1.,0.,0.), (2.,2.2,0.,0.), (2.,1.2,2.,4.)]:
            u = np.zeros(8192)
            u[40] = 1.
            y = propagate(u, .01, rate)
            self.assertTrue(np.all(y[:40] == 0))
            self.assertLessEqual(float(np.vdot(y,y).real), 1.0000001)
            self.assertAlmostEqual(y.real.sum(), response(0, rate).real, delta=.0001)
        self.assertAlmostEqual(np.linalg.norm(propagate(u,.01,(2.,1.,0.,0.))),1.)
        self.assertAlmostEqual(response(0,(2.,2.,0.,0.)).real,0.)

    def test_sign(self):
        from .microwave import predict
        for sign, g, h in [(1, 2., 1.1), (-1, 1., 2.)]:
            run = predict((g,h,0.,0.), 5., .025)
            self.assertGreater(sign*run["forward"],0.)
            self.assertLess(abs(run["forward"]-run["reference"]),.2)
