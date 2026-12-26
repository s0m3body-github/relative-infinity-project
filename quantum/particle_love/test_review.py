"""Counterexamples for uncertainty, independent selection and the frozen split."""
import math
import unittest

import numpy as np

from foundations.local_dynamics.entanglement.connectivity.choice.sampling import standard_errors
from . import model, transfer


class Errors(unittest.TestCase):
    def test_pair_units_and_shared_draws(self):
        # Four draws: neither flips, only A, only B, both.
        a = dict(record_changed=.75, a_changed=.5, b_changed=.5, order_delta=0.,
                 index_changed=1., first=.5, local_chsh=1.)
        s = standard_errors(a, 4)
        self.assertAlmostEqual(s["record_changed"], math.sqrt(.75*.25/4))
        self.assertAlmostEqual(s["order_delta"], math.sqrt(2/4))
        self.assertAlmostEqual(s["first"], math.sqrt(.75/4))
        self.assertAlmostEqual(s["local_chsh"], math.sqrt(3/4))
        self.assertEqual(s["index_changed"], 0.)
        # If both signs change together the product never changes.
        a.update(a_changed=.75, b_changed=.75)
        self.assertEqual(standard_errors(a, 4)["order_delta"], 0.)
        with self.assertRaises(ValueError):
            standard_errors(dict(a, record_changed=.1), 4)

    def test_sum_rule_away_from_ties(self):
        a = np.array([[.9, -.1], [-.3, .7], [.2, -.8], [-.7, -.1]])
        b = a[::-1]
        np.testing.assert_array_equal(model.compare(a, b)["independent"],
                                      np.sign(a.sum(1))*np.sign(b.sum(1)))

    def test_linear_projection_includes_calibration(self):
        inputs = model.data()["plus"]
        q = transfer.evaluate(*inputs, 0)
        self.assertEqual(q["calibration"], [2, 3, 4, 5])
        self.assertTrue(all(i > 5 for i in q["assessment"]))
        n, obs, err = inputs
        train = n <= 5
        h = model.basis(n)[-1]
        self.assertAlmostEqual(q["covariance"][0][1],
            h[~train][0]*h[~train][1]/sum((h[train]/err[train])**2))
        for rho in transfer.CORRELATIONS:
            fit = transfer.evaluate(n, obs, err, rho)
            other = transfer.evaluate(n, obs+(~train)*.1, err, rho)
            for key in ("visibility", "prediction", "covariance"):
                self.assertEqual(fit[key], other[key])
            self.assertNotEqual(fit["chi2"], other["chi2"])

    def test_invalid_splits_and_precision(self):
        n, y, s = model.data()["mixed"]
        for bad in (n*0+2, n+1):
            with self.assertRaises(ValueError):
                transfer.evaluate(bad, y, s, 0)
        for err, rho in ((s*0, .5), (s, 1)):
            with self.assertRaises(ValueError):
                transfer.evaluate(n, y, err, rho)
        self.assertFalse(transfer.evaluate(n, y+5, s, 0)["physical"])
