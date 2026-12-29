import unittest

from . import score, trials


class Counts(unittest.TestCase):
    def test_denominators(self):
        rows = []
        for i, p in sorted(trials.KEYS):
            x = tuple(trials.TOTALS[i] * (k + 2) / 9 for k in p)
            rows.append(trials.Trial((i, p), x, x, "ok", True))
        self.assertEqual(score.hits([rows], trials.TOTALS), (9, 18, 6, 18))
        self.assertEqual(score.hits([[]], trials.TOTALS), (0, 0, 0, 0))
        self.assertEqual(score.hits([rows], trials.TOTALS, screen=True), (0, 0, 0, 0))
        self.assertEqual(score.hits([rows], trials.TOTALS, reverse=True), (0, 0, 6, 0))
        summary = score.describe([[rows, []]], trials.TOTALS)
        self.assertEqual([x["rate"] for x in summary.values()], [0.5] * 4)
