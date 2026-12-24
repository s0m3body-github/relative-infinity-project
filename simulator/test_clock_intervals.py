"""Calibration steps observable through integrated clock readings."""

import unittest

from cosmology.expansion_rate.acoustic.recombination.supplies.local_clocks import (
    intervals,
)


class ClockIntervalTest(unittest.TestCase):
    def test_partition_and_open_ends(self):
        # A long reading of B against two short readings of A determines B - A.
        edges = [(0, 5, "A"), (5, 13, "A"), (0, 13, "B"), (13, 16, "C")]
        solve = intervals.Calibrations(edges)
        self.assertEqual(len(solve.pivots), 1)
        self.assertTrue(solve.identifies("A", "B"))
        self.assertFalse(solve.identifies("A", "C"))
        self.assertEqual(solve.cycles, 1)

    def test_differently_weighted_instruments(self):
        solve = intervals.Calibrations([(0, 5, "A"), (5, 13, "B"), (0, 13, "C")])
        self.assertEqual(len(solve.pivots), 1)
        self.assertFalse(solve.identifies("A", "B"))
        self.assertTrue(solve.identifies_linear({"A": 5, "B": 8, "C": -13}))

    def test_published_split_recovers_six_era_changes(self):
        earlier, extra = intervals.input_tables()
        data = earlier + extra
        full = intervals.audit(data)
        self.assertEqual(full["evaluations"], 186)
        self.assertEqual(
            (full["equal_window_rank"], full["cycle_rank_for_offsets"]), (14, 15)
        )
        self.assertEqual(sum(r["all_cycles"] for r in full["steps"].values()), 6)
        reduced = intervals.audit(
            [r for r in data if (r["start"], r["end"]) != ("59424", "59429")]
        )
        self.assertFalse(any(r["all_cycles"] for r in reduced["steps"].values()))
