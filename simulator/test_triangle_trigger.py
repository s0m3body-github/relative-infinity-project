"""Exact checks for the reference, onset identity, and passing-pulse bounds."""

from fractions import Fraction
import unittest

from gravity.quantum_exchange.triangle.trigger import relational as trigger


class RelationalTrigger(unittest.TestCase):
    def test_reference_moves_compensate_counts_at_both_ends(self):
        cap = 4
        for s in (1, 2, 3):
            for a in range(cap + 1):
                for b in range(cap + 1):
                    state = (s, a, b, 2 * cap - a - b)
                    for counter in (False, True):
                        for dest in trigger.reference_moves(
                            state, cap, counter=counter
                        ):
                            self.assertEqual(sum(dest[1:]), 2 * cap)
                            self.assertGreaterEqual(min(dest[1:]), 0)
                            self.assertIn(
                                state,
                                trigger.reference_moves(dest, cap, counter=counter),
                            )

    def test_central_energy_shift_aligns_the_unique_ground_packet(self):
        for n in (1, 2, 7, 24, 128):
            w = [min(m, 2 * n - m) for m in range(1, 2 * n)]
            self.assertEqual(trigger.alignment_generator(w, n), [0] * len(w))
            v = [Fraction((-1) ** m * m, m + 1) for m in range(1, 2 * n)]
            h = trigger.alignment_generator(v, n)
            form = sum(a * b for a, b in zip(v, h))
            edge_sum = sum(
                w[i] * w[i + 1] * (v[i] / w[i] - v[i + 1] / w[i + 1]) ** 2
                for i in range(len(w) - 1)
            )
            self.assertEqual(form, edge_sum)

    def test_interference_paths_give_the_predicted_probability(self):
        # For a real or a quarter-turned B packet the two paths have
        # equal or opposite signs at each final state, respectively.
        for n in (1, 2, 7, 24):
            cap = 2 * n
            w = [min(i, cap - i) for i in range(cap + 1)]
            for q in (0, 1):
                plus = sum(
                    ((w[i - 1] if i else 0) + (-1) ** q * (w[i + 1] if i < cap else 0))
                    ** 2
                    for i in range(cap + 1)
                )
                norm = sum(x * x for x in w)
                ratio = Fraction(plus, norm)
                self.assertEqual(ratio, trigger.onset_ratio(n, "tagged", q))
                self.assertLessEqual(ratio / 4, 1)
            self.assertEqual(
                trigger.onset_ratio(n, "tagged", 0)
                + trigger.onset_ratio(n, "tagged", 1),
                4,
            )

    def test_source_graph_cannot_resolve_ideal_onset(self):
        both = [(k, v) for k, v in trigger.onset_readings().items() if set(v) == {2, 3}]
        self.assertEqual(len(both), 1)
        k, values = both[0]
        upper = trigger.terminal_bound((k + Fraction(1, 2)) * trigger.COLUMN_NS)
        self.assertGreater(sum(p[1] for p in values.values()), upper)

    def test_passing_pulse_uniform_error_budget(self):
        self.assertLess(trigger.contrast_bound(128), Fraction(9, 10))
        self.assertLess(trigger.contrast_bound(256), trigger.contrast_bound(128))
