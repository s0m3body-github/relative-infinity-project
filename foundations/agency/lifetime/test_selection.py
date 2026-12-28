"""Distinguish a changed posterior from a biased surviving population."""
from fractions import Fraction as F
import unittest

from .selection import compare, filtered, readout
from .planner import Planner


class Filter(unittest.TestCase):
    def test_select(self):
        agent = Planner(6)
        for command, expected in (("constant", F(1,2)),("prefer0",F(15,16)),
                                 ("prefer1",F(1,16))):
            before, after = filtered(agent,command)
            self.assertEqual(before,F(1,2))
            self.assertEqual(after,expected)

    def test_first_memory(self):
        result = compare(14,8)
        self.assertEqual(result["hit"],result["full"])
        self.assertEqual(result["prefer0_hit"],result["full"])
        self.assertEqual(result["constant_hit"],result["constant_erased"])

    def test_truncation(self):
        rows = readout()
        self.assertEqual(rows["birth"]["disagree"],[0,0])
        self.assertIn([3,8,8],rows["venture"]["survival_only"])
