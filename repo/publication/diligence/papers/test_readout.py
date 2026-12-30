"""Tests for a fixed single-win experiment. All no-clicks count."""
import unittest
from scipy.stats import binom
from . import flags, loss, readout as r


class Readout(unittest.TestCase):
    def test_explicit_game(self):
        for v in (.8, .90, 1.):
            for rates in ([.99]*4, [1, .6, 1, 1], [.94, .99, .94, .98]):
                p = loss.erased(loss.source(0, v), rates)
                self.assertAlmostEqual(r.win(p), .8+.4*flags.witness(p, "C"))
                self.assertAlmostEqual(r.win(p, fair=True), .5+loss.score(p)/16)
                self.assertAlmostEqual(max(r.win(p)-.8, 0), .4*flags.floor(v, rates))

    def test_tilt(self):
        for b in [.5, .501, .6, .75, .85, .95, .99, 1]:
            for v in [.90, 1]:
                for rates in ([b]*4, [1, b, 1, 1]):
                    p = r.assign_b(loss.erased(loss.source(loss.tilt(b), v), rates))
                    self.assertAlmostEqual(r.win(p), r.prediction(v, rates))
        self.assertGreater(r.prediction(1., [1, .6, 1, 1]), .8)

    def test_forecast(self):
        for p0, p1 in ((.8, .80), (.875, .88), (.80, .8002), (.80, .85)):
            row = r.forecast(p0, p1)
            if p1 <= p0:
                self.assertIsNone(row)
                continue
            n, k = row["trials"], row["reject"]
            self.assertLessEqual(binom.sf(k-1, n, p0), .05)
            self.assertGreater(binom.sf(k-2, n, p0), .05)
            self.assertGreaterEqual(binom.sf(k-1, n, p1), .8)

    def test_no_detections_or_source(self):
        p = loss.erased(loss.source(0), [0]*4)
        self.assertAlmostEqual(r.win(p), .8)
        self.assertAlmostEqual(r.win(.999*p+.001*loss.erased(loss.source(0), [1]*4)),
                               .8+.0004*flags.floor(1., [1]*4))
