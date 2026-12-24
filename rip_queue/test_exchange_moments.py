import unittest
import numpy as np


class ExchangeMoments(unittest.TestCase):
    def test_population_and_signed_coherence_from_free_phases(self):
        from .exchange_moments import circle, coordinates, products, phases, inverse

        rng = np.random.default_rng(42)
        poles = np.array(
            [[-0.54 + 0.01j, -0.51 + 0.003j], [-0.57 + 0.02j, -0.48 + 0.007j]]
        )
        u = np.array([[0.4, -1.7], [1.81, 0.6]])
        base = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
        ds = rng.normal(size=(2, 4, 2)) + 1j * rng.normal(size=(2, 4, 2))
        coeff = circle(base, ds, poles)
        z = phases(poles, u)
        np.testing.assert_allclose(inverse(poles, z), u)
        amps = base + (ds * (u * (1 + poles) / (1 + poles * u))[:, None, :]).sum(axis=0)
        x = coordinates(z[None])[0]
        for i, j in [(0, 0), (3, 2), (2, 3)]:
            self.assertAlmostEqual(
                abs(
                    x @ products(coeff, i, j)
                    - sum(amps[i] * amps[j].conj() * [0.25, 0.75])
                ),
                0,
                places=9,
            )

    def test_exclusion_requires_checkable_positive_dual_margin(self):
        from .exchange_moments import relaxation

        # The first pair can have real part at most one.
        a = np.zeros((1, 12))
        a[0, 0] = -1
        self.assertEqual(relaxation(a, np.array([-1.3]))["status"], "excluded")
        self.assertNotEqual(relaxation(a, np.array([-0.8]))["status"], "excluded")

    def test_psd_cuts_exclude_impossible_three_pair_relation(self):
        from .exchange_moments import relaxation

        a = np.zeros((3, 12))
        a[0, 0] = -1
        a[1, 2] = -1
        a[2, 4] = 1
        result = relaxation(a, np.full(3, -0.93))
        self.assertEqual(result["status"], "excluded")
        self.assertGreater(result["certificate_margin"], 0)
