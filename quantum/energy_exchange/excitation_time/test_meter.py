"""Prediction and conservation checks for a two-output forward pointer."""
import unittest
import numpy as np
from . import meter, study


class ForwardTest(unittest.TestCase):
    def test_nominal_ten_ns_two_readouts(self):
        pair = meter.earlier_protocol()
        self.assertAlmostEqual(pair["peak"], .637, delta=.001)
        self.assertAlmostEqual(pair["same_input_window"], .453, delta=.001)
        self.assertLess(abs(pair["z"]), 1.)
        self.assertTrue(all(.63 < sample < .66 for sample in pair["sensitivity"]))

    def test_one_opportunity(self):
        through, other = meter.two_paths(1e-5)
        self.assertAlmostEqual(sum(through), 1/9)
        self.assertAlmostEqual(sum(through) + sum(other), 1.)
        self.assertAlmostEqual(meter.read(through, 1e-5), -1.)
        self.assertAlmostEqual(meter.read(other, 1e-5), .5)
        self.assertAlmostEqual(meter.read(through + other, 1e-5), 1/3)
        self.assertTrue(np.all(through >= 0) and np.all(other >= 0))

    def test_causal_meter(self):
        # A later input or later pointer rotation cannot change earlier counts.
        t = np.arange(120.)
        x = np.exp(-((t - 35)/10)**2)
        a = meter.cascade(t, x, 3., 12, np.zeros(len(x)))
        x[80:] = 0.
        b = meter.cascade(t, x, 3., 12, .01*(t >= 80))
        np.testing.assert_array_equal(a[:80], b[:80])

    def test_two_implementations(self):
        for label, p in study.panels().items():
            run = study.exchange(p.pulse, p.od, 32, 1.)
            predicted = study.ratio(run, p.window)
            report = meter.forward(p.pulse, p.od, p.window, 1e-5, 32, 1.)
            self.assertLess(abs(report["balance"]), 1e-10)
            self.assertGreater(report["all_ns"], 0)
            self.assertGreater(min(report["through"] + report["other"]), 0)
            self.assertAlmostEqual(report["ratio"], predicted, delta=1e-5)
            if label in "eg":
                self.assertLess(report["through"][0], report["through"][1])
                self.assertGreater(report["other"][0], report["other"][1])
