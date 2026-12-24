"""Physical and selection controls for the December cross-field experiments."""

import unittest
from math import comb, pi
from itertools import product


class CrossFieldTests(unittest.TestCase):
    def test_elastic_dipole_includes_incident_identity(self):
        from quantum.electron_current.collision_light.response.distorted_return.backward_exchange import (
            rotate,
        )

        cols = [
            [0, 0, [0.0, 0.0], [0.0, 0.0], 0],
            [1, 0, [0.1, 0.0], [0.2, 0.0], 0],
            [2, 1, [0.0, 0.0], [0.0, 0.0], 0],
        ]
        for sign in (-1, 1):
            out, defect = rotate(cols, 0, "singlet-elastic-p", (1, sign), pi / 2)
            self.assertAlmostEqual(abs(complex(*out[2][2])), 1.0)
            self.assertAlmostEqual(complex(*out[0][2]).real, -1.0)
            self.assertEqual(out[1], cols[1])
            self.assertEqual(out[2][3], cols[2][3])
            self.assertLess(defect, 1e-14)
            back, _ = rotate(out, 0, "singlet-elastic-p", (1, sign), -pi / 2)
            self.assertAlmostEqual(abs(complex(*back[2][2])), 0.0)
        a, _ = rotate(cols, 0, "elastic-p", (1, 1), 0.3)
        b, _ = rotate(cols, 0, "elastic-p", (1, -1), 0.3)
        self.assertAlmostEqual(complex(*a[2][3]), -complex(*b[2][3]))

    def test_number_of_balanced_ring_layouts(self):
        from gravity.spherical_collapse.exchange.ordering import layouts

        for n in (4, 6, 8):
            direct = {}
            for seq in product((0, 1), repeat=n):
                if sum(seq) == n // 2:
                    k = sum(a == b == 0 for a, b in zip(seq, seq[1:] + seq[:1]))
                    direct[k] = direct.get(k, 0) + 1
            self.assertEqual(dict(layouts(n)), direct)
            self.assertEqual(sum(direct.values()), comb(n, n // 2))
