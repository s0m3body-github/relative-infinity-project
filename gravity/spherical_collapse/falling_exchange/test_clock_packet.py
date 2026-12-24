"""Finite two-rail wavefunction and the phase of a clock on a falling packet."""

from unittest import TestCase


class MovingClockPacket(TestCase):
    def test_initially_exterior_clock_has_a_readable_fringe_inside(self):
        from .clock_packet import propagate

        data = propagate(800, 1200)
        self.assertGreater(data["initial_mass_outside"], 0.999)
        self.assertGreater(data["both_labels_inside_min"], 0.99)
        self.assertGreater(data["conditional_visibility"], 0.99)
        self.assertLess(abs(data["mean_radius"] - data["ray_radius"]), 0.01)
        self.assertLess(
            abs(data["conditional_clock_time"] - data["ray_proper_time"]), 0.0005
        )

    def test_one_local_late_signal_is_detected_at_the_distant_endpoint(self):
        from .receiver import local_signal

        reading = local_signal(4, "0.985836")
        self.assertGreater(reading["detected"].low, 0.005)
        self.assertTrue(reading["final_norm"].contains(1))
