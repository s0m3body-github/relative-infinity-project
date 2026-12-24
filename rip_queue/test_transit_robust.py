"""Both coherent amplitudes and the independent integral must follow a new bare column."""

import unittest
from types import SimpleNamespace
import numpy as np
from . import transit_robust as r


class Replacement(unittest.TestCase):
    def test_refined(self):
        old = dict(
            visible=[0, 1, 13],
            labels=np.array([[0, 13], [1, 13], [13, 12], [13, 14]]),
            start=np.zeros((2, 4), complex),
        )
        new = dict(
            visible=[0, 1, 14],
            labels=np.array([[0, 13], [1, 13], [14, 14], [14, 12]]),
            start=np.array([[1, 2, 3, 4], [5, 6, 7, 8]], complex),
        )
        beam = SimpleNamespace(initial={"two_p": 7.0})
        d = SimpleNamespace(
            beam=beam,
            d=SimpleNamespace(base=np.zeros((2, 4, 2), complex)),
            packets={13: old},
            mapping={13: [(k, np.ones((2, 3, 2)) * k) for k in (1, 2, 3)]},
            integral={13: [(2, np.array([1j, 1.0]), np.array([0.25, 0.75]))]},
        )
        b = r.refined(d, new)
        self.assertIs(d.packets[13], old)
        self.assertIs(b.packets[13], new)
        self.assertEqual(d.beam.initial["two_p"], 7.0)
        self.assertEqual(b.beam.initial["two_p"], 7.0 + 4 + 0.75 * 80)
        np.testing.assert_array_equal(b.integral[13][0][1], [4 + 1j, 9])
        self.assertEqual([k for k, _ in b.mapping[13]], [1, 3, 2])
        np.testing.assert_array_equal(b.d.base[0, 2], [19.0, 43.0])
        self.assertEqual(abs(d.d.base).max(), 0.0)
        self.assertEqual(abs(b.d.base[:, 0]).max(), 0.0)

    def test_quarantine(self):
        self.assertEqual(r.NEW, 54.3945)
        self.assertNotIn(r.NEW, [k[0] for k in r.tp.columns()])
        self.assertEqual(len(r.tests()), 8)
        self.assertEqual(len(set(r.tests())), 8)
