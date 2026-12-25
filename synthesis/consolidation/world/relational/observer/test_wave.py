"""Check the local equations away from the matched or unforced subspaces."""
import math
import unittest

import numpy as np

from . import wave


class CheckWave(unittest.TestCase):
    def test_instantaneous_balance(self):
        y = np.linspace(.001,.027,27)
        y[12:16] = .0064, .006, .0048, .15
        f = np.array([.008+.01j, .023-.04j, -.07j])
        def rates(y):
            return np.array(wave.flow(y,f,(1.7,1.7,.45),50.))
        dy = rates(y)
        c,s,j,eta = y[12:16]
        self.assertAlmostEqual(y[12:15]@dy[12:15],0.)
        # Differentiate the entire instantaneous invariant mass including b changes.
        def body(v):
            e = wave.mass(v,50.)
            return e*np.array([math.cosh(v[15]),math.sinh(v[15])])
        h = 1.e-5
        observed = (body(y+h*dy)-body(y-h*dy))/(2*h)
        k,r,w = dy[18:].reshape(3,3).sum(axis=1)
        np.testing.assert_allclose(observed,[k-r-w,k+r-w],rtol=0.,atol=2.e-10)
        self.assertAlmostEqual(dy[17],math.exp(eta))

    def test_quiet_body_retains_both_signs(self):
        for c in (-.01,.01):
            y = np.zeros(27)
            y[12] = c
            dy = wave.flow(y,[0j]*3,(2.,2.,.4),50.)
            np.testing.assert_equal(dy[:17],np.zeros(17))
            self.assertEqual(wave.mass(y,50.),1.)

    def test_prepared_incidence_does_not_depend_on_response(self):
        pulses, _ = wave.launch("main",0)
        start = pulses[0][0]
        self.assertAlmostEqual(abs(wave.pulse(start+24,start,48,1.,.01))**2,.01/18.)
        self.assertEqual(wave.pulse(start-1,start,48,1.,.01),0j)
