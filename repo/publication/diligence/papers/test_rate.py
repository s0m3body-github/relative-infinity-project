"""Adverse controls for the four-node preparation and measurement screen."""
import unittest
from math import sqrt
from . import rate as r


class RateTests(unittest.TestCase):
    def test_deadline(self):
        for speed in (1, 245/220, 3600):
            self.assertEqual(r.capacity(speed, 0), 0.)
            self.assertAlmostEqual(r.capacity(speed, None), 6*speed/11)
            for age in (1, 60, 600, 3600):
                self.assertAlmostEqual(r.capacity(speed, age), r.integrate(speed, age),
                                       delta=1e-10*speed)
                self.assertLessEqual(r.capacity(speed, age), 6*speed/11+1e-10)
            self.assertAlmostEqual(r.capacity(speed, 60, .5), r.capacity(speed, 60)/2)
        for args in ((0, 1), (1, -1), (1, None, 2)):
            with self.assertRaises(ValueError):
                r.capacity(*args)

    def test_asymmetric_link_faults(self):
        for hub in r.SITES:
            self.assertAlmostEqual(r.score(hub, 1, "XYZ"), 4+2*sqrt(2))
            for errors in ("XXX", "YYY", "ZZZ", "XYZ", "---"):
                expected = r.score(hub, .92, errors)
                self.assertAlmostEqual(expected, r.direct(hub, .92, errors))
                self.assertAlmostEqual(r.win(expected, 1), .8+(expected-6)/20)
            self.assertLess(r.score(hub, .92), 6)
        self.assertLess(r.score("A", 1, read=.971), 6)
        self.assertGreater(r.score("A", .999), 6)

    def test_flags_and_grid(self):
        cases = r.screen()
        self.assertEqual([x["single"]["trials"] for x in cases],
                         [30_000_000, 80_000, 30_000, 5_000])
        self.assertEqual(cases[0]["single"]["reject"], 24_003_605)
        for row in cases:
            self.assertGreaterEqual(row["all"]["power_floor"], .8)
            self.assertLessEqual(row["all"]["size_cap"], .05)
            self.assertAlmostEqual(row["win"], r.win(row["visibility"]*(4+2*sqrt(2)), .99))
        self.assertLess(r.win(4+2*sqrt(2), .82), .8)
        self.assertGreater(r.geometry(8)["slack_us"], 0)
        self.assertLess(r.geometry(7)["slack_us"], 0)
        self.assertGreater(r.geometry(16)["slack_us"], r.geometry(8)["slack_us"])
