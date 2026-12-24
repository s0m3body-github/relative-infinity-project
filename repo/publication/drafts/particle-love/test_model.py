"""Physical and numerical controls for the Particle Love example."""
import math
import unittest

import numpy as np

from .model import Q, basis, bounds, compare, data, fit, local_table


class Controls(unittest.TestCase):
    def test_axes_and_limits(self):
        h = basis(np.array([2, 6, 15]))
        np.testing.assert_array_equal(h[0], [1, 5, 14])
        self.assertAlmostEqual(h[-1, 0], math.sqrt(2))
        np.testing.assert_allclose(h[200], (h[0] + h[-1]) / 2)
        self.assertEqual(len(Q), 401)

    def test_two_arrows_in_illustration(self):
        # Candidates are parallel to A and antiparallel to B.
        c = math.sqrt(0.5)
        r = compare(np.array([[1., -c]]), np.array([[c, -1.]]))
        self.assertEqual([r[k].item() for k in ("a_sender", "b_receiver",
                                               "a_receiver", "b_sender")], [1, 1, -1, -1])
        self.assertTrue(r["record_changed"][0])
        self.assertEqual(r["order_delta"][0], 0)

    def test_index_need_not_change_record(self):
        r = compare(np.array([[1., .7]]), np.array([[.7, 1.]]))
        self.assertTrue(r["index_changed"][0])
        self.assertFalse(r["record_changed"][0])

    def test_local_choices(self):
        xy = np.array([[.9, -.1], [-.3, .7], [.2, -.8]])
        np.testing.assert_array_equal(abs(local_table(xy, xy[::-1])), [2, 2, 2])

    def test_same_contrast_fails(self):
        n, obs, err = data()["plus"]
        lo, hi = bounds(n, obs, err)
        self.assertEqual((n[lo.argmax()], n[hi.argmin()]), (14, 11))
        self.assertGreater(lo.max(), hi.min())

    def test_long_chains_do_not_set_short_fit(self):
        original = data()
        changed = data()
        for n, obs, _ in changed.values():
            obs[n > 5] += 1
        a, b = [fit(series, "short", 0.) for series in (original, changed)]
        self.assertEqual(a["q"], 1.)
        self.assertEqual(a["best_cost"], b["best_cost"])
        for key in original:
            source, other = a["series"][key], b["series"][key]
            self.assertEqual(source["training"], [2, 3, 4, 5])
            self.assertEqual(source["mixture"]["visibility"], other["mixture"]["visibility"])
            self.assertEqual(source["reference"], source["mixture"])
            self.assertNotEqual(source["mixture"]["hold_rms"], other["mixture"]["hold_rms"])
