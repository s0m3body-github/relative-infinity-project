import unittest
from fractions import Fraction as Q

from gravity.quantum_exchange.triangle import registers as r
from gravity.quantum_exchange.triangle.full_controller.source import source_derivatives
from simulator import standard


class TriangleExchange(unittest.TestCase):
    def test_path_is_the_sector_of_the_physical_moves(self):
        m_total = 6
        order = [
            (j, m, m_total - m - int(j == 3))
            for m in range(m_total + 1)
            for j in (2, 1, 3)
            if m_total - m >= int(j == 3)
        ]
        for i, v in enumerate(order):
            expected = order[max(0, i - 1) : i] + order[i + 1 : i + 2]
            self.assertCountEqual(r.transitions(v, m_total), expected)

    def test_register_overlap(self):
        for n in (1, 3, 8):
            for s in (-1, 0, 1):
                a, b = r.packet(n, s)
                re, im = a[1::3], b[1::3]
                z = sum(x * x + y * y for x, y in zip(re, im, strict=True))
                real = sum(
                    re[i - 1] * re[i] + im[i - 1] * im[i] for i in range(1, len(re))
                )
                imag = sum(
                    re[i - 1] * im[i] - im[i - 1] * re[i] for i in range(1, len(re))
                )
                expected = r.loop_overlap(n)
                self.assertEqual(
                    (Q(real, z), Q(imag, z)),
                    (expected, 0) if not s else (0, s * expected),
                )

    def test_closed_register_energy_and_error_enclosure(self):
        for s in (-1, 0, 1):
            value = r.evolve(6, s, Q(4, 3), 26)
            norm = sum(value.occupations)
            self.assertLessEqual(abs(norm - 1), value.contrast_error)
            self.assertEqual(value.register_quanta + value.occupations[2], 12 * norm)
        low = r.evolve(6, 1, Q(4, 3), 12)
        high = r.evolve(6, 1, Q(4, 3), 30)
        self.assertLess(
            abs(low.occupations[2] - high.occupations[2]),
            low.contrast_error + high.contrast_error,
        )

    def test_published_clock_and_phase_convention(self):
        for t in (100, 200):
            for phase in (-1, 0, 1):
                finite, bound = r.readout(t, phase, n=32)
                self.assertLess(bound, Q(1, 10**12))
                self.assertLess(
                    abs(float(finite) - standard.triangle_contrast(t, phase)),
                    4 * (2 * 3.142 * 0.002 * t) / 32,
                )
        self.assertGreater(r.readout(100, 1)[0], 0)
        self.assertLess(r.readout(100, -1)[0], 0)

    def test_counter_rotating_terms_force_the_three_source_weights_to_agree(self):
        for cap in (2, 4, 8):
            self.assertEqual(r.source_witnesses(cap), [(2, 0), (0, -1)])

    def test_one_circulating_history_forces_common_source_weights(self):
        for n in (1, 2, 7, 128):
            with self.subTest(n=n):
                v = source_derivatives(n)
                overlap = r.loop_overlap(n)
                self.assertEqual((v[2, "bare"], v[2, "resonant"]), (560, 0))
                self.assertEqual(v[3, "bare"], -3360 * overlap)
                self.assertEqual(v[3, "resonant"], -1120 * overlap)
                # At n=1 there is no relative phase coherence.
                self.assertEqual(bool(overlap), n > 1)
        v = source_derivatives(24, "locked")
        self.assertEqual(
            v[2, "bare"] * v[3, "resonant"] - v[3, "bare"] * v[2, "resonant"],
            Q(-1883834596000000, 1532808577),
        )
