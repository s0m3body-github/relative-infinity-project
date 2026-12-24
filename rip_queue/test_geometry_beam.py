"""Fresh collision energies must retain distinct checkpoints and complete waves."""

import unittest
from . import geometry_beam as gb


class Beam(unittest.TestCase):
    def test_nodes(self):
        self.assertTrue(54.3943 < gb.ENERGIES[0] < 54.3945)
        self.assertTrue(54.3943 in gb.ENERGIES and 54.3945 in gb.ENERGIES)
        for n in (34, 36):
            jobs = gb.jobs(n)
            self.assertEqual(len(jobs), 113 * len(gb.ENERGIES))
            self.assertEqual(len({gb.approach.name(*v) for v in jobs}), len(jobs))
            self.assertEqual(set(j for m, e, j in jobs[:113]), set(range(113)))
            self.assertEqual([j for m, e, j in jobs[:16]], list(range(1, 17)))
            self.assertTrue(all(m == n for m, e, j in jobs))
        self.assertIn(54.406, gb.ENERGIES)
