"""The probe rule acts in both spins and has no energy or detector argument."""

import unittest
import numpy as np
from . import approach_laws as laws
from .pair_matrix import change


class Tests(unittest.TestCase):
    def test_difference_is_dark_for_equal_amplitudes(self):
        for j in (3, 7, 12):
            m = laws.kernel(j, "difference-scalar")
            np.testing.assert_allclose(m[0], m[1])
            v = np.arange(18)
            np.testing.assert_allclose(m[0] @ np.r_[v, v], 0, atol=1e-14)
            self.assertGreater(np.r_[v, -v] @ m[0] @ np.r_[v, -v], 0)
            for rule in laws.RULES:
                k = laws.kernel(j, rule)
                np.testing.assert_allclose(k, k.transpose(0, 2, 1))
                self.assertEqual(k.shape, (2, 36, 36))
            self.assertAlmostEqual(
                np.linalg.norm(laws.kernel(j, "core-dipole")[0, 0, 1:3]),
                1 / 1.5 / np.sqrt(3),
            )

    def test_multi_strength_matches_direct(self):
        rng = np.random.default_rng(42)

        def rand(*shape):
            return rng.normal(size=shape) + 1j * rng.normal(size=shape)

        packet = dict(
            green=rand(2, 36, 36), incident=rand(2, 36), outgoing=rand(2, 7, 36)
        )
        for rule in ("core-dipole", "difference-scalar", "equal-opposite"):
            k = laws.kernel(4, rule)
            for f, delta in zip(
                [0.0, -0.8, 0.2],
                laws.response(packet, k, [0.0, -0.8, 0.2]),
                strict=True,
            ):
                for s in (0, 1):
                    direct = change({key: v[s] for key, v in packet.items()}, f * k[s])
                    np.testing.assert_allclose(delta[s], direct, rtol=0, atol=1e-12)

    def test_selection_uses_all_25_and_no_elastic(self):
        loss = laws.loss_function(np.zeros(52), np.ones(52), np.ones(52) * 2)
        v = np.zeros((2, 52))
        v[:, 25:] = 100
        v[0, 24] = -1
        v[1, 0] = 2
        np.testing.assert_allclose(loss(v), [1 / 25, 1 / 25])


if __name__ == "__main__":
    unittest.main()
