"""Falsifiers, signs, source of scale and unit checks."""
import unittest
import numpy as np
from . import analysis as a


class TestTwoReports(unittest.TestCase):
    def setUp(self):
        self.x = np.array([[0, 0], [1, 0], [0, 1], [1, 1],
                           [4, 4], [6, 4], [4, 5], [6, 5]], float)
        self.cells = [np.arange(4), np.arange(4, 8)]
        self.p = a.project(self.x, self.cells)

    def test_separate_and_swapped(self):
        y = self.x.copy()
        y[4:] += [90, -10]
        np.testing.assert_allclose(self.p @ y, np.eye(2), atol=1e-12)
        self.assertAlmostEqual(a.det(self.p @ y[:, ::-1]), -1.)

    def test_one_signal(self):
        z = np.prod(self.x, axis=1)
        y = np.column_stack((z, 3*z+8))
        y[:4] += [15, 17]
        self.assertAlmostEqual(a.det(self.p @ y), 0.)

    def test_correlated_noise_one_trial(self):
        y = self.x.sum(axis=1)[:, None] * np.array([3, -1])
        noise = np.zeros_like(y)
        noise[1] = [3., 9.]
        self.assertAlmostEqual(a.det(self.p @ (y+noise)) + a.det(self.p @ (y-noise)), 0.)

    def test_nonlinear_readout_of_one_number(self):
        z = np.arange(6.)
        x = np.column_stack((z, z**2))
        self.assertAlmostEqual(a.det(a.project(x, [np.arange(6)]) @ x), 1.)

    def test_singular(self):
        with self.assertRaises(ValueError):
            a.project(self.x[:, [0, 0]], self.cells)

    def test_frozen_markers(self):
        y = a.conversions(self.x, self.cells, np.arange(8.)+10, np.ones(8))
        for k in ("constant_fixed2", "constant_fixed12"):
            self.assertAlmostEqual(a.det(self.p @ y[k]), 0.)
        self.assertAlmostEqual((self.p @ y["constant_fixed2"])[1, 1], 0.)
        self.assertGreater((self.p @ y["recorded_fixed2"])[1, 1], 0.)
        np.testing.assert_allclose(y["constant"], 4*y["estimated"])

    def test_pair_ties(self):
        x = np.array([[1., 3.], [2., 2.], [3., 1.]])
        y = np.array([[1., 3.], [2., 2.], [2., 4.]])
        z = a.ranks(x, y, [np.arange(3)])
        self.assertEqual(z["pairs"], 3)
        self.assertEqual(z["both"], 1/3)
        self.assertEqual(z["reversed"], 0)
        self.assertAlmostEqual(z["first"], 2.5/3)
        self.assertAlmostEqual(z["second"], 1/3)

    def test_total_uses_scale_conditions(self):
        f = {k: np.ones(8) for k in ("SOA", "S1", "S2", "S2Diff")}
        f.update(RT1=self.x[:, 0], RT2=self.x[:, 1], ITT=self.x.sum(axis=1))
        row = a.report("total", f, np.arange(8), None)
        np.testing.assert_allclose(row["fits"]["duplicated"], np.ones((2, 2)))

    def test_paired_shuffle(self):
        y = self.x[:, [1, 1]]
        np.testing.assert_allclose(a.shuffled(self.p, y, self.cells, 11), 0., atol=1e-13)
