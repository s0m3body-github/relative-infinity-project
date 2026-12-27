"""A local receiver has no access to the true fault history."""
from unittest import TestCase
from . import flight as f


class Return(TestCase):
    def test_returned_pair(self):
        import json
        from .flight_study import evaluate, check_common
        row = json.loads(json.dumps(evaluate("rate4")))
        check_common(row)
        row["common"]["1.0"][0] += .01
        with self.assertRaises(ValueError):
            check_common(row)

    def test_counts(self):
        for laps, hits in ((12, [160, 80, 80]), (11, [142])):
            self.assertEqual(f.faults(laps, "Z")["hits"][:len(hits)], hits)

    def test_two_flips(self):
        self.assertAlmostEqual(f.logical(.000001)/1e-12, 21, delta=.001)
        self.assertAlmostEqual(f.logical(.5), .5)

    def test_receivers(self):
        for laps in (11, 12):
            self.assertAlmostEqual(f.terminal(0., laps)["bell"], 1.)
            self.assertAlmostEqual(f.terminal(.5, laps)["bell"], .25)
            self.assertAlmostEqual(f.terminal(.5, laps)["parity"], .5)
            self.assertAlmostEqual(f.terminal(0., laps, offset=3)["parity"], 0.)
        self.assertLess(f.terminal(.01, 12)["kept"], 1.)

    def test_incoherent(self):
        for r in (0., .001, .01, .1):
            for a, b in zip(f.dense(1-2*r), f.scores(r)):
                self.assertAlmostEqual(a, b)
