"""Global obstruction to retuning a fixed complex angular correction."""

import unittest
import numpy as np
from . import approach_transfer as t


class TransferTests(unittest.TestCase):
    def test_strict_separation_without_assumed_amplitude_bound(self):
        # Inside the unit disk, but x >= 2. A real y cannot help.
        q = np.array([[-1.0, 0, 0, 1], [2.0, -1, 0, 0]])
        c = t.separate(q)
        self.assertGreater(t.verify(q, c), 0)
        q[1, 0] = 1.0
        self.assertIsNone(t.separate(q))
        with self.assertRaises(ValueError):
            t.verify(q, {0: -1, 1: 1})

    def test_spin_freedom(self):
        q = np.array([[-1.0, 0, 0, 1, 0, 0, 0], [2.0, 0, 0, 0, -1, 0, 0]])
        self.assertIsNone(t.separate(q))
        common = t.group(q, (0, 0))
        self.assertGreater(t.verify(common, t.separate(common)), 0)

    def test_reconstruct_arbitrary_complex_value(self):
        def read(z):
            return np.array([3 + abs(1j + 2 * z[0]) ** 2 - abs(3j + z[1]) ** 2])

        z = np.array([1.5 - 2j, -0.2 + 0.8j])
        np.testing.assert_allclose(t.interpolate(read, 2) @ t.vector(z), read(z))

    def test_loose_quadratics_bound_coefficient_uncertainty(self):
        q = np.array([[0.2, 0.0, 0.0, 0.0, 2.0, -3.0, 5.0]])
        lower = t.loosen(q)
        self.assertEqual(lower[0, 3], 0.0)
        for gain in [1.0e-6, 1.0, 1.0e4]:
            z = t.vector(np.array([1.0e6j, gain * (0.5 - 2j)]))
            self.assertGreater(
                float(((q - lower) @ z)[0]), 1e-12 * (1 + sum(abs(z[4:])))
            )


if __name__ == "__main__":
    unittest.main()
