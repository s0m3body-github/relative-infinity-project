"""An intermediate panel must retain the full prespecified split and controls."""
import unittest
import numpy as np


class Composition(unittest.TestCase):
    def test_stationary_relay(self):
        from . import composition as m
        # The intermediate local standard cannot change the comparison.
        f = np.array([.88, .97, .99])
        v2 = np.array([.09, .11, .01])
        np.testing.assert_allclose(m.difference("gr", f, v2), 0., atol=1e-14)
        a = 1/f - 1
        b = 1/np.sqrt(1-v2) - 1
        np.testing.assert_allclose(m.difference("add", f, v2), -a*b, atol=1e-14)
        for name, coefficient in m.s.BETA.items():
            np.testing.assert_allclose(m.difference(name, f, v2),
                2*coefficient*np.sqrt(a*b)-a*b, atol=1e-14)
        self.assertGreater(m.difference("p25", f, v2).min(), 0)
        self.assertLess(m.difference("m25", f, v2).max(), 0)

    def test_missing_and_unrelated_packets(self):
        from . import star as s
        with self.assertRaises(ValueError):
            s.reduce([], 0, case_only="primary")
        with self.assertRaises(ValueError):
            s.reduce([], 0, case_only="unknown")
        with self.assertRaises(ValueError):
            s.reduce([], 0)
        i = s.GRID.index(("correlated", 0))
        data = {"index": i, "case": "correlated", "block": 0,
                "results": dict.fromkeys(s.PAIRS[0])}
        with self.assertRaises(ValueError):
            s.reduce([({"block": str(i)}, {"star.json": data})], 0, case_only="primary")

    def test_forecast_metric(self):
        from . import composition as m
        self.assertAlmostEqual(m.distance(np.array([2., 3.]), np.diag([4., 9.])), np.sqrt(2))
        self.assertAlmostEqual(m.distance(np.zeros(2), np.eye(2)), 0.)

    def test_only_three_tails_and_one_shared_covariance(self):
        from . import composition as m
        errors = np.random.default_rng(42).standard_normal((128,29))
        record = {"scores":m.s.joint.scores(np.zeros(29), errors)}
        self.assertEqual(m.tails(record), dict(joint=1., astrometry=1., spectra=1.))
        np.testing.assert_allclose(m.metric(record), np.cov(errors[:64].T))
