from unittest import TestCase
from . import loop


class Loop(TestCase):
    def test_clean(self):
        for early in (False, True):
            for c in (0, 1):
                for g in (0, 1):
                    row = loop.trial(c, g, early)
                    self.assertAlmostEqual(row["decision"], c ^ g)
                    self.assertAlmostEqual(row["return"], 1)
                    self.assertAlmostEqual(row["rule"], c)
                    self.assertAlmostEqual(row["blank"], 1)

    def test_replay_damages_early_echo(self):
        for cut in ("out", "back"):
            for early in (False, True):
                row = loop.trial(0, 1, early, cut=cut)
                self.assertAlmostEqual(row["decision"], .5)
                self.assertAlmostEqual(row["return"], .5 if early else 1)
                self.assertAlmostEqual(loop.trial(0, 1, early, cut=cut, keep=False)["return"], 1)

    def test_record(self):
        for mark in ("keep", "undo"):
            for early in (False, True):
                row = loop.trial(1, 0, early, mark=mark)
                self.assertAlmostEqual(row["return"], .5 if early and mark=="keep" else 1)

    def test_negative(self):
        with self.assertRaises(ValueError):
            loop.trial(0, 0, False, cut="wrong")
