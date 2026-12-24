"""Small counterexamples for the signed-port and interval calculations."""

import unittest
import numpy as np
from . import interval_audit as a


class Tests(unittest.TestCase):
    def test_isometry_including_unobserved_output(self):
        for local in (True, False):
            for mode in (0, 1, 2):
                inputs = (
                    np.array([0.6, 0.8j]),
                    np.array([0.36, 0.64]),
                    np.array([0.8j, 0.7]),
                    np.array([1.0, -1.0]),
                    1.0,
                    local,
                    mode,
                    False,
                )
                delta, loss = a.solve(*inputs)
                for transform in ([-1.0, 1.0], [1.0, 1.0, 1.0]):
                    source = [0, 1] if len(transform) == 2 else [0, 1, 1]
                    x = np.asarray(transform) / np.sqrt(np.bincount(source)[source])
                    clone, emission = a.solve(*inputs, source=source, factor=x)
                    np.testing.assert_allclose(clone, delta[source] * x, atol=1e-14)
                    np.testing.assert_allclose(
                        emission, loss[source] * x**2, atol=1e-14
                    )
                    self.assertAlmostEqual(
                        sum(abs(inputs[0][source] * x + clone) ** 2 + emission), 1
                    )
        broken, _ = a.solve(*inputs, source=[0, 1], factor=[-1.0, 1.0], rebuild=True)
        self.assertGreater(abs(broken[1] - delta[1]), 0.01)

    def test_separating_weights_and_feasible_control(self):
        r = a.certificate(["a", "b"], [[1.0, -2.0], [-2.0, 1.0]])
        self.assertLess(r["verified_upper"], 0)
        self.assertEqual(len(r["witness"]), 2)
        self.assertGreaterEqual(
            a.certificate(["a", "b"], [[2.0, -1.0], [-1.0, 2.0]])["margin"], 0
        )

    def test_count_ratios_are_constrained_before_dividing(self):
        lo, hi = a.constraints([[1.0, 2.0], [5.0, 10.0]], 0.4, 0.6)
        np.testing.assert_allclose(lo, hi)
        self.assertAlmostEqual(lo[1], 5 * lo[0])
        with self.assertRaises(ValueError):
            a.constraints([[1.0, 0.0]], 0.4, 0.6)

    def test_one_shared_scale_for_all_measurements(self):
        # The first and second rows can pass separately at opposite scales.
        v = a.scale_columns([[1.1], [0.8]], [1.0, 1.0], [1.05, 1.05])
        self.assertLess(a.certificate(list(range(4)), v)["verified_upper"], 0)
