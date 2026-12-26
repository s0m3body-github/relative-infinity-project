"""Known optical agreement does not restore the moving-body numerator."""
import unittest
import numpy as np
from . import direction as d


class DirectionalTests(unittest.TestCase):
    def test_isotropic_stress(self):
        for axes, rank in (("icosa", 6), ("cube", 3)):
            lines = d.axes(axes)
            self.assertEqual(d.design(lines)["rank"], rank)
            np.testing.assert_allclose(lines.T@lines/len(lines), np.eye(3)/3, atol=1e-12)

    def test_two_light_rays(self):
        p = np.array([1., 1., 0., 0.])
        other = np.array([1., -1., 0., 0.])
        for q, expected in ((p, 0), (other, 8)):
            self.assertAlmostEqual(d.reference(p, q), expected)
            self.assertAlmostEqual(d.directional(p, q, d.axes("icosa")), expected)
            self.assertAlmostEqual(d.scalar(p, 2)*d.scalar(q, 2), 4.)

    def test_identical_null_projections(self):
        witness = d.ambiguity()
        self.assertAlmostEqual(witness["projection_difference"], 0.)
        np.testing.assert_allclose(witness["rest"], [4., 6.])

    def test_distinct_optical_residuals(self):
        for case in d.optical()["observations"]:
            self.assertEqual([x["passes"] for x in case["rows"]], [False, False, True])
