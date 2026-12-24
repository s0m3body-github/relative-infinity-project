import unittest
import numpy as np
from .shape_amplitudes import FreeSources, reciprocal_defect
from .interior_detector import observables


class FreeAmplitudes(unittest.TestCase):
    def test_reciprocity_defect_for_known_source_and_incompatible_scalar(self):
        k = np.array([[.4,.2],[.2,-.3]])
        b = np.array([.3+.2j, .7j])
        g = np.diag([.8+.1j,.6j])
        y = np.linalg.solve(np.eye(2)+k@g,-k@b)
        self.assertLess(reciprocal_defect(b,g,y), 1e-12)
        self.assertAlmostEqual(reciprocal_defect(np.array([1j]), np.zeros((1,1)), np.ones(1)),1)

    def test_derivatives_and_independent_detector(self):
        rng = np.random.default_rng(59)
        channels = ("two_s", "two_p", "excitation", "s_over_p", "lam")
        base = rng.normal(size=(5,4,2)) + 1j*rng.normal(size=(5,4,2))
        modes = rng.normal(size=(5,4,2,2)) + 1j*rng.normal(size=(5,4,2,2))
        speed = rng.uniform(.3,1,(5,4))
        model = FreeSources(base, speed, modes, np.arange(5), channels)
        p = np.array([-.3,.2,.6,.7])
        y, jac = model.evaluate(p)
        amps = base + np.einsum("acsn,n->acs", modes, p[:2]+1j*p[2:])
        oracle = [observables(a[None], s)[c][0] for a,s,c in zip(amps,speed,channels)]
        np.testing.assert_allclose(y, oracle)
        for i, step in enumerate(np.eye(4)*1e-6):
            numeric = (model.evaluate(p+step)[0]-model.evaluate(p-step)[0])/2e-6
            np.testing.assert_allclose(jac[:,i], numeric, rtol=1e-6, atol=1e-7)
