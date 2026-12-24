"""One recorded component recovers a missing component only with distinct phases."""

import unittest
from foundations.local_dynamics.motion_phase.molecular_qutrit.proton_phase import study


class PhaseSteps(unittest.TestCase):
    def test_sheared_receiver_and_a_completely_withheld_channel(self):
        def read(x, y):
            return [
                complex(9 + 3 * a + 2 * b, -6 - a + 4 * b)
                for a, b in ((x, y), (-y, x), (-x, -y), (y, -x))
            ]

        ref, target = read(2, -1), read(-3, 4)
        for src in ("i", "q"):
            a, b = study.transfer(
                ref, [study.component(z, src) for z in target[:3]], src
            )
            h, k = study.opposed(target)
            ch = "q" if src == "i" else "i"
            self.assertAlmostEqual(a, study.component(h, ch))
            self.assertAlmostEqual(b, study.component(k, ch))

    def test_half_turn_has_no_second_direction(self):
        z = 2 + 3j
        cycle = [z, z, -z, -z]
        h, k = study.opposed(cycle)
        self.assertEqual(study.axis_ratio(h, k), 0)
        self.assertEqual(study.axis_ratio(z, 1j * z), 1)
        self.assertEqual(study.fourth(cycle[:3], "pair"), cycle[3])
        self.assertNotEqual(study.fourth(cycle[:3], "quarter"), cycle[3])
        self.assertEqual(
            [a.real for a in cycle],
            [a.real for a in [2 - 3j, 2 - 3j, -2 + 3j, -2 + 3j]],
        )

    def test_reference_axis_can_predict_a_signed_echo(self):
        rot = 0.6 + 0.8j
        ref = [1 + 1j, 1j, -1 - 2j, 2 - 1j]
        signals = [v * rot * a for v, a in zip(ref, (2, -4, 1, -1))]
        axis = study.reference_offset(signals, ref)
        self.assertAlmostEqual(abs((axis / rot).imag), 0)
        for e, r in zip(signals, ref):
            known = "i" if abs((axis * r).real) >= abs((axis * r).imag) else "q"
            target = "i" if known == "q" else "q"
            self.assertAlmostEqual(
                study.project(study.component(e, known), axis * r, known),
                study.component(e, target),
            )

    def test_signed_mean_from_one_time_channel(self):
        import cmath

        omega = 0.37
        samples = [
            complex(-2, 3) * cmath.exp(1j * omega * (n - 7.5)) for n in range(16)
        ]
        for ch, dest in (("i", "q"), ("q", "i")):
            pred, gain = study.time_forecast(
                [17 + study.component(z, ch) for z in samples], omega, ch
            )
            self.assertAlmostEqual(
                pred, sum(study.component(z, dest) for z in samples) / 16
            )
            self.assertGreater(gain, 0)
        with self.assertRaises(ValueError):
            study.time_forecast([2] * 16, 0, "i")

    def test_entire_reserved_waveform_and_zero_frequency(self):
        import cmath

        omega = -0.47
        samples = [
            complex(3, 2) * cmath.exp(1j * omega * (n - 15.5)) for n in range(32)
        ]
        for ch, dest in (("i", "q"), ("q", "i")):
            pred = study.waveform([study.component(z, ch) for z in samples], omega, ch)
            self.assertLess(
                max(abs(v - study.component(z, dest)) for v, z in zip(pred, samples)),
                1e-12,
            )
        with self.assertRaises(ValueError):
            study.waveform([1] * 32, 0, "q")

    def test_pulse_and_receiver_phases_are_separate(self):
        for turn in (1, 1j, -1, -1j):
            self.assertEqual(study.hahn_phase(turn, turn, 1), turn)
            self.assertEqual(study.hahn_phase(1, turn, 1), turn**2)
            self.assertEqual(study.hahn_phase(turn, turn, turn), 1)
