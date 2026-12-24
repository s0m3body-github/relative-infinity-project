"""Contracts for the independent energy and angular truncation checks."""

import unittest

from . import pattern_sectors as ps


class Sectors(unittest.TestCase):
    def test_reserved_energy_grid(self):
        for shard, n in enumerate((34, 36)):
            jobs = ps.tasks("spread", shard)
            self.assertEqual(len(jobs), 100)
            self.assertEqual(
                set(jobs),
                {
                    (n, (54400 + d) / 1000, j)
                    for j in range(3, 13)
                    for d in (-200, -100, -50, -25, -10, 10, 25, 50, 100, 200)
                },
            )

    def test_wide_spread(self):
        for shard in (0, 1):
            jobs = ps.tasks("spread", shard) + ps.tasks("wings", shard)
            self.assertEqual(len(jobs), len(set(jobs)))
            self.assertEqual(len(jobs), 160)
            for n, e in {(n, e) for n, e, _ in jobs}:
                self.assertEqual(
                    {j for a, b, j in jobs if (a, b) == (n, e)}, set(range(1, 17))
                )

    def test_enlargement(self):
        jobs = ps.tasks("extend", 0) + ps.tasks("extend", 1)
        self.assertEqual(len(set(jobs)), len(jobs))
        self.assertEqual(len(jobs), 34 * 6)
        for n in (12, 34, 36):
            for e in (100, 54.4, 50, 57):
                self.assertEqual(
                    {j for a, b, j in jobs if (a, b) == (n, e)}, {1, 2, 13, 14, 15, 16}
                )
