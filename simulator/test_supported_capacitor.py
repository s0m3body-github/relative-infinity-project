import unittest
from fractions import Fraction as F

from gravity.quantum_exchange.supported_capacitor.source import (
    counterexamples,
    example,
    finite_event,
)
from gravity.quantum_exchange.supported_capacitor.variables import examples, moments


class SupportedCapacitor(unittest.TestCase):
    def test_relocating_cut_during_switch_motion(self):
        for x in (F(-1), F(0), F(1, 3), F(1)):
            for speed in (F(0), F(-1, 2), F(3, 7)):
                with self.subTest(x=x, speed=speed):
                    row = example(x, speed)
                    self.assertEqual(row["whole_rate"], 0)
                    self.assertEqual(row["gate_port_power"], row["device_rate"])
                    self.assertNotEqual(row["cut_rates"]["1"], row["cut_rates"]["0"])

    def test_finite_step_includes_switch_work(self):
        for h in (F(1, 7), F(1, 3), F(1)):
            event = finite_event(h)
            self.assertLess(event["delivered_gate_work"], 0)
            self.assertGreater(event["switch_work"], 0)
            self.assertEqual(event["closed_energy_change"], 0)

    def test_variables_with_equal_energy_and_different_responses(self):
        row = examples()
        self.assertEqual(row["spatial_a"]["force"], row["spatial_b"]["force"])
        self.assertNotEqual(
            row["spatial_a"]["force_gradient"], row["spatial_b"]["force_gradient"]
        )
        self.assertEqual(moments((F(3), F(5)), (F(2), F(2)))["spread"], 0)
        self.assertEqual(
            [r["later_electric"] for r in row["oscillator_phase"]],
            [F(49, 50), F(1, 50)],
        )

    def test_uncoupled_oscillator_preserves_separate_charge(self):
        self.assertEqual(example(microwave_moves=False)["microwave_energy_rate"], 0)
        self.assertLess(example()["microwave_energy_rate"], 0)

    def test_source_normalization_and_spatial_counterexample(self):
        witness = counterexamples()
        self.assertEqual(witness["monopole_increments_per_unit_energy"], [1, 2])
        self.assertEqual(witness["extra_monopole"], 0)
        self.assertEqual(witness["extra_dipole"], 0)
        self.assertEqual(witness["tidal_work_times_c_squared"], F(5, 21))
        self.assertEqual(witness["rf_determinant"], -F(7, 135))
