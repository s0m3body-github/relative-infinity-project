"""One orbit must forecast both observables with no leakage from 2018."""

import unittest
import numpy as np
from . import joint, fit, observations


class Joint(unittest.TestCase):
    def test_reserved_dates_do_not_calibrate(self):
        a = joint.configuration("primary")
        self.assertEqual((a.a.sum(), a.b.sum()), (40, 96))
        params, coef = joint.estimate(a, 1, fit.START)
        pred = joint.project(a, params, coef, 1)
        self.assertEqual(pred.shape, (29,))
        np.testing.assert_allclose(
            pred, joint.project(a, params, coef, 1, True), atol=1.0e-9, rtol=0.0
        )
        unperturbed = a.obs.copy()
        a.x[~a.a] += 30
        a.v[~a.b] -= 100
        np.testing.assert_array_equal(a.white(a.x, a.y, a.v), unperturbed)
        np.testing.assert_array_equal(joint.project(a, params, coef, 1), pred)
        self.assertAlmostEqual(
            np.mean((pred[-19:] - (a.v[~a.b] + 100)) ** 2) ** 0.5, 96.18, places=1
        )

    def test_covariance_and_shared_epochs(self):
        for case in joint.CASES:
            a = joint.configuration(case)
            C = joint.covariance(a, case)
            self.assertEqual(C.shape, (2 * a.na + len(a.rv),) * 2)
            np.testing.assert_allclose(np.diag(C), np.r_[a.sx, a.sy, a.sv] ** 2)
            np.linalg.cholesky(C)
            self.assertEqual(len(joint.observed(a)), 31 if case == "flagged" else 29)
        self.assertEqual(len(joint.configuration("primary").v), 115)

    def test_paired_score(self):
        rng = np.random.default_rng(42)
        errors = rng.normal(size=(400, 29))
        self.assertGreater(joint.scores(np.zeros(29), errors)["joint"]["tail"], 0.95)
        self.assertLess(joint.scores(np.ones(29) * 9, errors)["joint"]["tail"], 0.05)
        with self.assertRaises(ValueError):
            joint.reduce_case([])
