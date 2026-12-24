"""Scheduled controls for contact, use, reassignment and receiver timing."""
import unittest
from math import sqrt
import numpy as np
from . import records as r, contacts as c, memory as m, receiver as d


class Contacts(unittest.TestCase):
    def test_strong_and_idle(self):
        for p, q, first, second in [(1, 0, 2*sqrt(2), sqrt(2)), (.5, .5, 0, 2*sqrt(2))]:
            np.testing.assert_allclose(c.matrix_scores(p, q), [first, second], atol=1e-12)

    def test_same_information_different_disturbance(self):
        a, b = c.pointer(.875, .125), c.pointer(1., .25)
        self.assertAlmostEqual(a[0], b[0])
        self.assertGreater(a[1], b[1])
        for p, q in [(.875, .125), (1., .25)]:
            g, f = c.pointer(p, q)
            np.testing.assert_allclose(c.matrix_scores(p, q), c.scores(g, f), atol=1e-12)

    def test_lottery_bound(self):
        for g in np.linspace(0, 1, 51):
            a, b = c.scores(g, 1-g)
            self.assertAlmostEqual(a + 2*b, 4*sqrt(2))
        for row in c.sequential(0).values():
            self.assertGreater(row["lottery_margin_low"], 0)

    def test_swap(self):
        for v in [0., .605, 1.]:
            b, s = c.swap(v, 0)
            self.assertAlmostEqual(b, (1+3*v)/4)
            self.assertAlmostEqual(s, (1+v)/4)
            for k in range(3):
                for sign in (-1, 1):
                    np.testing.assert_allclose(c.branches(k, sign, v, 0),
                                               c.trace_weights(k, sign, v), atol=1e-12)
                    for n in (2, 4, 8, 16):
                        w = c.branches(k, sign, v, n)
                        self.assertEqual(sum(w), 1)
                        self.assertTrue(min(w) >= 0)
                        self.assertAlmostEqual(w[0]+c.branches(k, -sign, v, n)[0], .5)

    def test_archive(self):
        self.assertEqual(len(r.inputs()), 29)
        self.assertEqual(sum(x[0] for x in d.states().values()), 2272)
        self.assertEqual(len(d.gates()), 8)
        self.assertAlmostEqual(d.gates()["15 ns"]["avg"][0], .702233289599)
        self.assertAlmostEqual(d.messages()["no ff"][0], .50051329014)
        for link in ("AB", "BC"):
            self.assertTrue(all(.5 < x < 1 for x in d.link(link)))

    def test_receiver(self):
        v = np.array([.6, .5, .4])
        np.testing.assert_allclose(d.recover(v, "none"), [.5]*3)
        np.testing.assert_allclose(d.recover(v, "x"), [.8, .5, .5])
        np.testing.assert_allclose(d.recover(v, "z"), [.5, .5, .7])
        np.testing.assert_allclose(d.recover(v, "both"), [.8, .75, .7])
        self.assertEqual(d.timeline(10, 1, "masked", "spent"), (10, 20, False))
        self.assertEqual(d.timeline(10, 1, "readable", "retained"), (10, 11, True))
        self.assertEqual(d.timeline(10, 1, "masked", "renewed"), (10, 20, True))
        with self.assertRaises(ValueError):
            d.timeline(0, 1, "readable", "spent")

    def test_storage(self):
        for pulse in ("wP", "woP"):
            for axes in ("XY", "Z"):
                for drive in ("wL", "woL"):
                    x, y, u = m.series(drive, pulse, axes)
                    self.assertEqual(len(x), 15)
                    self.assertTrue(np.all(np.diff(x)>0) and np.all(u>0))
                    self.assertEqual(y.shape, (2*len(axes), len(x)))
                    truth = .84*np.exp(-x/2400)
                    bank = m.curves(x, "exp", 41)
                    fit, params = m.fit(bank, truth[None, :], np.full(len(x), .03))
                    self.assertLess(float(np.max(abs(fit-truth))), .05)
                    self.assertEqual(params.shape, (1, 3))

    def test_receiver_control(self):
        for mode in ("masked", "readable"):
            report = d.relay(mode, "spent", 0, 2048)
            self.assertEqual(report["count"], 2048)
            self.assertAlmostEqual(report["expected"]["second"], .5)
            if mode == "masked":
                self.assertEqual(report["expected"]["early"], .5)
            else:
                self.assertGreater(report["expected"]["early"], .6)

    def test_record_together_with_cost(self):
        for alpha in (-1., 0., .25, 1.):
            sums = d.joint_record(.4, alpha)
            self.assertAlmostEqual(sums["readout"], 0.)
            self.assertAlmostEqual(sums["probe"], 0.)
            self.assertAlmostEqual(sums["product"], .4*alpha)
            self.assertAlmostEqual(sums["tv"], abs(.4*alpha))
        with self.assertRaises(ValueError):
            d.joint_record(.4, 1.01)
