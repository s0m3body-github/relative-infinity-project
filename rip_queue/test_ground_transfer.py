import unittest
from numpy.polynomial import Polynomial as Poly


class GroundTransfer(unittest.TestCase):
    def test_denominator_crossing_in_original_parameter_is_removable(self):
        from .ground_transfer import change_variable

        n, d = Poly([1, 2, 3]), Poly([1, -0.4, 1.3])
        a, b = change_variable(n, -1.5, 0.2), change_variable(d, -1.5, 0.2)
        for t in (0.0, 0.25, 0.5, 1.0):
            u = -1.5 + 1.7 * t
            x = u / (1 + u)
            self.assertAlmostEqual(a(t) / b(t), n(x) / d(x))
        self.assertAlmostEqual(a(0.5 / 1.7) / b(0.5 / 1.7), 3 / 1.3)

    def test_bound_and_scattering_discriminate_sign(self):
        from .ground_transfer import costs

        c = costs(54.4, 0)
        self.assertLess(c["slower"][1], 0)
        self.assertGreater(c["storage"][1], 0)
        self.assertEqual(c["mixed_energy_envelope"], (c["slower"][1], c["storage"][1]))
        self.assertTrue(
            all(b > 0 for key, (_, b) in c.items() if key.startswith("return"))
        )
