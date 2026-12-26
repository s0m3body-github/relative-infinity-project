"""The earlier integer scheme and precomputed roots are excluded from this calculation."""
import unittest
from flint import acb, arb
from . import spectral as s


class Validation(unittest.TestCase):
    def test_input_and_linear_counts(self):
        self.assertLess(abs(s.normalize()-arb("1.22588185")), arb("2e-7"))
        self.assertEqual(s.linear(), [149, 10])

    def test_axis_reflection(self):
        a, b = [s.transfer(acb(0, h)) for h in (1, -1)]
        for x, y in zip(a, b, strict=True):
            self.assertTrue(x.overlaps(y.conjugate()))
            self.assertLess(x.rad(), arb("1e-10"))

    def test_broad_data_cannot_certify(self):
        with self.assertRaises(ArithmeticError):
            s.halfplane([acb(arb(1, 2), 0)])
        with self.assertRaises(ArithmeticError):
            s.contraction(acb(1), acb(0), arb(1))
        with self.assertRaises(ArithmeticError):
            s.contraction(acb(0), acb(2), arb(1))

    def test_transport_symmetry_and_direct_axis(self):
        f, g = s.transfer(acb(0))
        self.assertTrue(f.imag.contains(0) and g.imag.contains(0))
        self.assertLess((f+g).real, 1)
