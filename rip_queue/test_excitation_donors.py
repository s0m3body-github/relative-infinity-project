import unittest
import numpy as np
from . import excitation_donors as donors


class Donors(unittest.TestCase):
    def test_only_named_group_pays(self):
        for v in (0.04, -0.05, 0.0):
            old = np.array([0.5 + 0.2j, 0.7j, -0.1])
            mask = np.array([False, True, True])
            new = donors.pay(old, mask, v)
            self.assertEqual(new[0], old[0])
            self.assertAlmostEqual(
                np.linalg.norm(old) ** 2 - np.linalg.norm(new) ** 2, v
            )
        with self.assertRaises(ValueError):
            donors.pay(old, mask, 0.51)

    def test_reciprocal_completion(self):
        for raw in [
            [1, 0, 0],
            [0.8j, -0.2j, 0.3 + 0.2j],
            [0.2 + 0.1j, -0.2, 0.3j, 0, 0.4],
        ]:
            z = np.array(raw, dtype=complex)
            z /= np.linalg.norm(z)
            u = donors.complete(z)
            np.testing.assert_allclose(u[:, 0], z, atol=1e-14)
            np.testing.assert_allclose(u.T, u, atol=1e-14)
            np.testing.assert_allclose(u.conj().T @ u, np.eye(len(z)), atol=1e-14)
