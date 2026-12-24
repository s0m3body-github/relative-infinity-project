"""Cross-check staggered source geometry and its direct two-component evolution."""
import unittest
import numpy as np
from . import local as l
from . import turn as t


class Local(unittest.TestCase):
    def test_normal_and_tensor_convention(self):
        for normal, raw in l.NORMALS.items():
            basis, h = l.tensors(normal)
            np.testing.assert_allclose(basis@np.array(raw), 0., atol=1.e-13)
            np.testing.assert_allclose(np.trace(basis, axis1=1, axis2=2), 0., atol=1.e-13)
            flat = basis.reshape(2, 9)
            np.testing.assert_allclose(flat@flat.T, np.eye(2), atol=1.e-13)
            if normal in t.FRACTIONS:
                np.testing.assert_allclose(h, t.FRACTIONS[normal], atol=1.e-13)
            else:
                self.assertGreater(h[0]-h[1], .1)

    def test_face_centres(self):
        q = np.zeros(16)
        q[0] = 1.
        for placement in ("pair", "four"):
            f = l.shift(q, 0, placement)
            self.assertAlmostEqual(f.sum(), 1.)
            self.assertAlmostEqual(f@(np.arange(-8,8)+.5).take((np.arange(16)+8)%16), 0.)
            np.testing.assert_allclose(f, f[::-1], atol=1.e-14)

    def test_body_and_oblique(self):
        for normal in ("body", "skew"):
            z = l.trial(16, 0, "product", "pair", normal, "half", "still")
            self.assertLess(max(z["errors"].values()), 1.e-10)
            if normal == "body":
                self.assertLess(z["peak_material_J"], 1.e-11)
            else:
                self.assertGreater(z["peak_material_J"], 1.e-9)
            for x in z["adverse"].values():
                self.assertGreater(abs(x), 1.e-9)

    def test_unregistered_locations(self):
        z = l.trial(16, 0, "product", "old", "skew", "half", "forward")
        self.assertGreater(z["errors"]["inertia"], 1.e-8)
        self.assertLess(z["errors"]["continuity"], 1.e-10)
