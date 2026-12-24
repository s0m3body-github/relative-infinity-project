import unittest
import numpy as np
from . import portal_phase as p


class Phase(unittest.TestCase):
    def test_signed_rotation_and_separation(self):
        y = np.array([-1268., 20226., -22762.])
        k, z = p.wrap(y, 21494.)
        np.testing.assert_array_equal(k, [0, 1, -1])
        np.testing.assert_allclose(z, -1268.)
        np.testing.assert_array_equal(k * 21494. + z, y)
        with self.assertRaises(ValueError):
            p.wrap(np.array([10500.]), 21494.)

    def test_same_visit_never_calibrates_itself(self):
        samples = [{"visit": v, "index": i, "period": per, "value": per * a}
                   for i, (v, per, a) in enumerate([("v", 11., .8), ("v", 10., .7),
                                                    ("w", 9., .1), ("x", 12., .1)])]
        result = p.predict(samples, samples[0])
        self.assertAlmostEqual(result["phase"], 1.1)
        self.assertAlmostEqual(result["time"], 1.05)

    def test_zero_binary(self):
        z = dict(PB=1., T0=58000., ECC=0., OM=0., OMDOT=0., PBDOT=0., A1=0., GAMMA=0.)
        np.testing.assert_array_equal(p.delay(z, np.array([58001., 58002.])), 0.)
        with self.assertRaises(ValueError):
            p.reduce([])
