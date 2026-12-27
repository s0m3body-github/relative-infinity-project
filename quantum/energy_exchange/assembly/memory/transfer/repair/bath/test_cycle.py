"""Passive refocusing is a statement about one cut and a specified interaction."""
from unittest import TestCase
from . import cycle as c


class Cycle(TestCase):
    def test_return(self):
        for a in "XYZ":
            row = c.path(0, a)
            self.assertEqual(row["six"][1:], a+"III")
            self.assertEqual(row["twelve"], "+"+a+"III")
            for axis in "XYZ":
                events = c.sensitivity(a, axis)
                self.assertEqual(events[:6], events[6:])

    def test_changed_delay(self):
        for d in (1, 2, 3, 6):
            self.assertEqual(c.counts(d)[:3], [0, 0, 0])
        self.assertGreater(sum(c.counts(12)[:3]), 0)
        self.assertEqual(c.counts(12), [160, 80, 80, 142])

    def test_renew(self):
        for d in range(1, 13):
            for r in (.001, .01, .5):
                for a, v in zip(c.scores(r, d, 1.), c.scores(r, 12, 0.)):
                    self.assertAlmostEqual(a, v)
                for a, v in zip(c.scores(r, d, 0.), c.locked(r, d)):
                    self.assertAlmostEqual(a, v)
