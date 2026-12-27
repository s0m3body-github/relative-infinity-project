from unittest import TestCase
from . import learn


class Compare(TestCase):
    def test_first_question(self):
        r = learn.study(1)
        self.assertGreater(r["side"],r["blind"])
        self.assertAlmostEqual(r["side"],r["joint"])

    def test_budget(self):
        r = learn.study(16)
        self.assertGreaterEqual(r["joint"],r["side"]-1e-12)
        self.assertGreater(r["side"],r["wins"])
        self.assertLessEqual(r["side"],r["informed"])
