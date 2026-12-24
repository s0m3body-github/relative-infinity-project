"""Exact checks of carrier transport, whole-state allocation and operational bounds."""

import unittest
from fractions import Fraction as Q

from simulator.local import ONE, ZERO, rotation
from quantum.electron_current.hajduch_electron_current import norm
from .carrier import (
    balanced,
    move_rank,
    path_protocol,
    site_budgets,
    spectator,
    transfers,
)
from .memory import certified_sizes


class CarrierTests(unittest.TestCase):
    def test_balanced_isometry_and_inverse(self):
        for u, v in ((ONE, ZERO), ((Q(7, 8), Q(-2, 3)), (Q(-2), Q(8, 7)))):
            state = [u, v]
            balanced(state, 0, 1)
            self.assertEqual(sum(map(norm, state)), norm(u) + norm(v))
            balanced(state, 0, 1, inverse=True)
            self.assertEqual(state, [u, v])

    def test_interference(self):
        for phase in [Q(i, 16) for i in range(16)]:
            events = list(path_protocol(phase))
            mid = site_budgets(events[3][2])
            self.assertEqual(mid, (Q(1, 2), Q(0), Q(1, 2)))
            self.assertEqual(
                site_budgets(events[-1][2])[1], (1 + rotation(phase)[0]) / 2
            )

    def test_all_rank_moves_and_reversal(self):
        for n in range(1, 13):
            for left in range(n + 1):
                for new_left in range(n + 1):
                    before, after = (left, n - left), (new_left, n - new_left)
                    crossed = [0, 0]
                    seen = set()
                    for s, count in enumerate(before):
                        for k in range(count):
                            v = move_rank(before, after, (0, 1), s, k)
                            seen.add(v)
                            crossed[s] += int(v[0] != s)
                            self.assertEqual(
                                move_rank(after, before, (0, 1), *v), (s, k)
                            )
                    self.assertEqual(
                        seen, {(s, k) for s, m in enumerate(after) for k in range(m)}
                    )
                    self.assertEqual(tuple(crossed), transfers(*before, new_left))
                    self.assertEqual(sum(crossed), abs(new_left - left))

    def test_counterflow_nonuniqueness(self):
        self.assertEqual(
            transfers(Q(1, 2), Q(1, 2), Q(1, 2), Q(1, 2)), (Q(1, 2), Q(1, 2))
        )
        with self.assertRaises(ValueError):
            transfers(1, 0, 0, 1)

    def test_hidden_label_and_record(self):
        rows = spectator()
        for rule in ("edge_update", "whole_configuration_update"):
            self.assertEqual(sum(r[rule] == 1 for r in rows), 2)
        self.assertEqual(
            sum((r["old"] == 1) != (r["edge_update"] == 1) for r in rows), 0
        )
        self.assertEqual(
            sum(
                (r["old"] == 1) != (r["whole_configuration_update"] == 1) for r in rows
            ),
            2,
        )

    def test_finite_encodings(self):
        sizes = certified_sizes()
        self.assertEqual([r[0] for r in sizes], [1571, 50])
        for _, previous, chosen in sizes:
            self.assertLess(chosen[1], Q(1, 1000))
            self.assertGreater(previous[0], Q(1, 1000))
