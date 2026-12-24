"""Moving source, falling oscillator, and distinguishable signals on the same links."""

from fractions import Fraction as F
from unittest import TestCase


class FallingExchangeTests(TestCase):
    def test_new_vacuum_ports_match_the_old_exterior_only_with_a_local_deposit(self):
        from gravity.spherical_collapse.falling_exchange import transport as m

        state = m.expose(4, [F(3, 5), F(1, 2)], 3, 60, 2)
        self.assertEqual(state.deposit, 1440)
        self.assertEqual(state.load, [F(3, 4), F(3, 5), F(1, 2)])
        self.assertEqual(m.sweep(4, state.load, 3), state.load)
        other = m.sweep(4, [0, *state.load[1:]], 3)
        self.assertNotEqual(other[1], state.load[1])
        self.assertEqual(other[2], state.load[2])
        self.assertEqual(m.busy_gain2(([1, 1, 1, 1], [1, 1, 0, 0])), F(3, 2))

    def test_same_contact_moves_matter_and_both_chiral_carriers(self):
        from gravity.spherical_collapse.falling_exchange import transport as m

        p = m.surface_state(F(0))
        self.assertTrue(p.radius.contains(10))
        self.assertTrue(p.radial_speed.contains(0))
        horizon = m.surface_state(m.ENERGY)
        self.assertTrue(horizon.radius.contains(1))
        self.assertTrue(horizon.clock_rate.low > F(99, 100))
        self.assertTrue(
            (horizon.radial_speed / horizon.clock_rate + m.ENERGY).contains(0)
        )
        self.assertEqual(m.rail_speed(F(3, 2), 1, False), -F(1, 2))
        self.assertEqual(m.rail_speed(F(3, 2), -1, True), F(5, 2))

    def test_both_channels_on_the_same_receiver_zero(self):
        from gravity.spherical_collapse import reference
        from gravity.spherical_collapse.falling_exchange.clocks import ClockGrid

        g = ClockGrid(48)
        from gravity.spherical_collapse.exterior.interval import I

        self.assertTrue(g.crossing().overlaps(4000 * I(*reference.proper_time(F(3)))))
        offset = g.first_fast
        self.assertLess(offset.high, 0)
        for t in (0, 160000, 195000, 196000, 198000):
            pulse = g.pulse(t)
            old = reference.pulse(F(t, 4000))
            self.assertTrue(pulse.radius.overlaps(I(*old.radius)))
            self.assertEqual(pulse.ordinary is None, old.arrival is None)
            if old.arrival:
                self.assertTrue(pulse.ordinary.overlaps(4000 * I(*old.arrival)))
            self.assertGreaterEqual(pulse.fast.high, offset.low)
        self.assertLess(g.pulse(196000).fast.high, g.pulse(198000).fast.low)

    def test_lattice_can_send_a_finite_probability_out_from_below_the_cut(self):
        from gravity.spherical_collapse.falling_exchange.packet import packet_record

        smooth = packet_record(200, -1, False)
        staggered = packet_record(200, -1, True)
        self.assertLess(smooth.probability.high, F(1, 100))
        self.assertGreater(staggered.probability.low, F(95, 100))
        self.assertTrue(smooth.norm.contains(1) and staggered.norm.contains(1))

    def test_closed_reversible_recorder_releases_a_previously_captured_message(self):
        from gravity.spherical_collapse.falling_exchange.transport import swap_memory

        incoming = (1, 0, 1, 1)
        self.assertEqual(swap_memory((0, 0, 0, 0), incoming), (incoming, (0, 0, 0, 0)))
        self.assertEqual(swap_memory(incoming, (0, 0, 0, 0)), ((0, 0, 0, 0), incoming))

    def test_spectra_from_the_published_eighteen_year_velocity_archive(self):
        from gravity.orbits.s2_redshift import observations
        from simulator.evidence import evaluate

        observations_all = observations.spectra()
        late = [r for r in observations_all if r.date >= "2018"]
        self.assertEqual((len(observations_all), len(late)), (115, 19))
        (test,) = evaluate(case="s2-moving-clock")
        pts = test["comparison"]["points"]
        self.assertEqual(len(pts), 19)
        for r, p in zip(late, pts, strict=True):
            self.assertEqual((r.velocity, r.sigma), (p["observed"], p["observed_se"]))
            self.assertLess(abs(p["hajduch_minus_standard"]), 1e-5)

    def test_selecting_the_long_wave_channel_requires_finite_preparation_accuracy(self):
        from gravity.spherical_collapse.falling_exchange.filters import (
            binomial_weight,
            minimum_fast_weight,
        )

        one = minimum_fast_weight(1)
        self.assertTrue(one.contains(F(1, 2)))
        pair = minimum_fast_weight(2)
        self.assertTrue(pair.overlaps(binomial_weight(2)))
        self.assertTrue(F("0.1816") < pair.low < pair.high < F("0.1818"))
        self.assertLess(minimum_fast_weight(8).high, binomial_weight(8).low)
        self.assertGreater(minimum_fast_weight(8).low, 0)
        self.assertGreater(minimum_fast_weight(9).low, F(1, 10**6))
        self.assertLess(minimum_fast_weight(10).high, F(1, 10**6))

    def test_returning_on_the_staggered_rail_changes_an_exterior_clock(self):
        from gravity.spherical_collapse.exterior.radar import reference_ticks
        from gravity.spherical_collapse.falling_exchange.clocks import converted_echo

        ordinary, mixed = converted_echo(32)
        self.assertTrue(ordinary.overlaps(reference_ticks("smooth")))
        self.assertTrue(250 < mixed.low < mixed.high < 300)

    def test_detectable_finite_packet_at_the_distant_receiver_from_the_first_late_tick(
        self,
    ):
        from gravity.spherical_collapse.falling_exchange.clocks import ClockGrid
        from gravity.spherical_collapse.falling_exchange.delivery import certificate

        pulse = ClockGrid(96).pulse(196000)
        cert = certificate(pulse.radius)
        self.assertTrue(cert["launch_radius"].high < 1)
        self.assertTrue(cert["receiver_radius"].low >= 100)
        self.assertTrue(cert["receiver_radius"].high < F("100.01"))
        self.assertTrue(F("0.99") < cert["delivery_probability_low"] <= 1)
