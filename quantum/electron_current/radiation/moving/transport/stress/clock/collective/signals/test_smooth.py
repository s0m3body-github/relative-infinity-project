"""An actuator can change timing errors without changing the source derivative."""
import unittest
import numpy as np
from . import smooth as s


class Actuator(unittest.TestCase):
    def test_transform(self):
        y, w = s.a.rule(256)
        x = np.array([0., .3, np.pi, 2*np.pi, 4*np.pi, 5*np.pi, 80., 134.])
        for mode, derivative in (("cosine", np.pi/2*np.sin(np.pi*y)),
                                 ("smooth", 8/3*np.sin(np.pi*y)**4)):
            direct = np.cos(np.outer(x, y-.5))@(w*derivative)
            np.testing.assert_allclose(s.transform(mode, x), direct, atol=1e-13)
            for k, value in zip(x, direct):
                self.assertLessEqual(abs(value), s.bound(mode, k)+1e-13)

    def test_primitive(self):
        y = np.array([-1., 0., .14, .35, .9, 1., 1.5])
        x, w = s.a.rule(128)
        for t in y:
            z = max(0., min(t, 1.))*x
            integral = max(0., min(t, 1.))*w@((t-z)*8/3*np.sin(np.pi*z)**4)
            self.assertAlmostEqual(s.primitive(t*32, 32)/32, integral, places=12)

    def test_frozen_failure_and_gain(self):
        trial = s.trial("local", 1, 128, 16)
        cosine, smooth = [trial["arms"][key]["pairs"][2] for key in ("cosine", "smooth")]
        self.assertAlmostEqual(cosine["series"][188], -.01841058, places=6)
        self.assertLess(smooth["envelope"], .00072)
        self.assertLess(abs(smooth["series"][188]), smooth["envelope"])
        self.assertFalse(trial["flags"])
