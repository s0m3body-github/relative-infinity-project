"""Conservation, source motion and two readouts of the same optical clock."""

import unittest
from fractions import Fraction as Q


class MaterialRedirector(unittest.TestCase):
    def test_return_area_encloses_the_independent_analytic_oscillator(self):
        from math import cos, exp, sin, sqrt

        from foundations.local_dynamics.contact_clock.waves.redirector.material import (
            GAMMA_T,
            OMEGA_T,
            refinement_bound,
            release,
            two_gates,
        )

        decay = float(GAMMA_T) / 2
        frequency = sqrt(float(OMEGA_T) ** 2 - decay**2)

        def direct(t):
            position = exp(-decay * t) * (
                cos(frequency * t) + decay / frequency * sin(frequency * t)
            )
            return (1 - position) / 2

        for r in (1, Q(-3, 5)):
            exact = two_gates(direct(1), direct(2), r)
            for n in (4, 17, 80):
                gates = release(n, r)["phase_from_light"]
                for estimate, truth, width in zip(gates, exact, refinement_bound(n, r)):
                    self.assertLessEqual(abs(float(estimate) - truth), width)

    def test_chamber_amplitude_only_bounds_a_resonant_background(self):
        from math import radians, sin

        from gravity.rotating_source.rotating_bars.circle import (
            chamber_bounds,
            minimum_gain,
        )

        self.assertAlmostEqual(
            minimum_gain([0.05, 0.05, 0.05], 8.0), sin(radians(2)) / 0.05
        )
        controls = chamber_bounds()
        self.assertEqual(len(controls["runs"]), 3)
        self.assertGreater(controls["minimum_velocity_gain"]["detector_y"], 0.1)
        self.assertLess(controls["minimum_velocity_gain"]["transmitter_y"], 0.01)

    def test_scattering_and_closed_moment_of_the_old_source(self):
        from foundations.local_dynamics.contact_clock.waves.redirector.material import (
            collision,
            shape_change,
        )

        before, after = collision()
        self.assertEqual(after[0][0], before[0][0])
        self.assertEqual(
            tuple(a - b for a, b in zip(after[0][1:], before[0][1:])),
            (-Q(3, 4), Q(3, 4)),
        )
        self.assertEqual(tuple(map(sum, zip(*before))), tuple(map(sum, zip(*after))))
        for beam in (*before, *after):
            e, px, py = beam
            self.assertEqual(e * e - px * px - py * py, 1)
        self.assertEqual(shape_change([(1, 1), (1, -1)]), (1, 0))
        self.assertEqual(shape_change([(1, 1), (2, -1), (1, 1)]), (0, 0))

    def test_passive_material_and_angular_recoil_at_every_step(self):
        from foundations.local_dynamics.contact_clock.waves.redirector.material import (
            step,
        )

        for s, u, gamma in (
            (1, 0, 0),
            (1, 0, Q(1, 100)),
            (Q(-1, 4), Q(1, 6), Q(1, 10)),
            (0, 0, 1),
        ):
            new_s, new_u, loss = step(s, u, Q(2, 7), gamma)
            self.assertEqual(s * s + u * u - new_s**2 - new_u**2, loss)
            self.assertGreaterEqual(loss, 0)
            self.assertEqual(new_u - u, -Q(2, 7) * (s + new_s) / 2)

    def test_two_receptions_from_geometry_and_from_optical_legs(self):
        from foundations.local_dynamics.contact_clock.waves.redirector.material import (
            release,
        )

        for n in (1, 2, 7, 32):
            for r in (1, Q(-3, 5)):
                z = release(n, r)
                self.assertEqual(z["phase_from_source"], z["phase_from_light"])
                self.assertEqual(z["emitted_fraction"], z["opposite_flux_sum"])
                self.assertEqual(z["emitted_fraction"] + z["remaining_fraction"], 1)
                self.assertEqual(z["net_normal_impulse"], 0)
                self.assertEqual(z["angular_impulses"][0], -z["angular_impulses"][1])

    def test_the_two_time_readings_and_all_finer_bound(self):
        from foundations.local_dynamics.contact_clock.waves.redirector.material import (
            refinement_bound,
            release,
        )

        for r, signs in ((1, (1, 1)), (Q(-3, 5), (-1, 1))):
            a = release(32, r)["phase_from_light"]
            b = release(96, r)["phase_from_light"]
            bounds = refinement_bound(32, r)
            for x, y, err, sign in zip(a, b, bounds, signs):
                self.assertLessEqual(abs(x - y), err + max(refinement_bound(96, r)))
                self.assertGreater(sign * x - err, 0)
            self.assertTrue(all(f > e for f, e in zip(bounds, refinement_bound(64, r))))

    def test_one_empty_half_period_gives_a_parameter_free_second_reading(self):
        from foundations.local_dynamics.contact_clock.waves.redirector.material import (
            half_cycle,
        )

        for decay in (0, Q(1, 4), Q(9, 10), 1):
            e, l = half_cycle(decay)
            self.assertEqual(l, 2 * e * (1 - e))
            er, lr = half_cycle(decay, Q(-3, 5))
            self.assertEqual(er, -Q(3, 5) * e)
            self.assertEqual(lr, -Q(3, 5) * l + Q(16, 25) * e)

    def test_known_source_rotor_phase_record(self):
        from gravity.rotating_source.virgo_phase.records import report

        row = report()
        self.assertEqual(row["case"], "virgo-rotor-phase")
        self.assertGreaterEqual(len(row["comparison"]["points"]), 3)
        self.assertGreater(
            min(row["split"]["targets_Hz"]), max(row["split"]["controls_Hz"])
        )
        for p in row["comparison"]["points"]:
            self.assertAlmostEqual(
                p["hajduch_minus_observed"], p["hajduch"] - p["observed"]
            )
            self.assertAlmostEqual(p["hajduch"], p["standard"], places=4)

    def test_asymmetric_illumination_transfers_normal_momentum_at_the_sheet(self):
        from foundations.local_dynamics.contact_clock.waves.redirector.material import (
            surface_exchange,
        )

        forward = surface_exchange(1, 0, Q(1, 2))
        reverse = surface_exchange(0, 1, Q(1, 2))
        self.assertEqual(forward["sheet_rate"], forward["right_out"])
        self.assertEqual(forward["field_energy_gain"], Q(3, 2))
        self.assertEqual(forward["field_energy_gain"], forward["source_work"])
        self.assertEqual(forward["source_normal_impulse_rate"], -1)
        self.assertEqual(
            forward["source_normal_impulse_rate"],
            -reverse["source_normal_impulse_rate"],
        )
        quiet = surface_exchange(0, 0, Q(1, 2))
        self.assertEqual(quiet["source_normal_impulse_rate"], 0)

    def test_symmetric_drives_and_measured_rotation_reversal(self):
        from gravity.rotating_source.rotating_bars.field import spectrum
        from gravity.rotating_source.rotating_bars.records import measurements, report

        data = measurements()
        self.assertEqual(len(data), 29)
        for harmonic in (2, 4):
            p = spectrum(0.30027, harmonic, 48, 128)
            self.assertNotEqual(p.imag, 0)
        r = report()
        self.assertEqual(len(r["comparison"]["points"]), 24)
        self.assertEqual(r["reversal"]["distance_mm"], 296.27)
        self.assertAlmostEqual(r["reversal"]["residual_degrees"], 4.38, places=1)
        self.assertGreater(r["reversal"]["required_fractional_extra_force"], 0.03)

    def test_published_control_sign_is_preserved_in_both_reductions(self):
        from gravity.rotating_source.virgo_phase.records import height_control, report

        data = report()
        self.assertGreater(
            data["printed_30_Hz_control"]["inferred_lag_us"], data["inferred_lag_us"]
        )
        self.assertAlmostEqual(
            height_control(True)["prediction_mrad"], 37.125, places=8
        )
        self.assertGreater(height_control(False)["prediction_mrad"], 38.5)

    def test_encoder_precision_bounds_both_half_cycle_readings(self):
        from foundations.local_dynamics.contact_clock.waves.redirector.material import (
            encode_decay,
            half_cycle,
        )

        for a in (Q(0), Q(1, 63), Q(31, 32), Q(1)):
            for r in (1, Q(-3, 5)):
                _, decoded = encode_decay(a)
                self.assertLessEqual(
                    max(
                        abs(x - y)
                        for x, y in zip(half_cycle(a, r), half_cycle(decoded, r))
                    ),
                    Q(1, 64),
                )

    def test_two_detunings_determine_the_source_phase_on_a_resonance_circle(self):
        from gravity.rotating_source.rotating_bars.circle import raw_reversal, recover

        b, c = 1 - 2j, -3 + 4j
        z = [b + c / (1 + 1j * t) for t in (0.25, -2, 3)]
        self.assertAlmostEqual(recover(z, b), c)
        raw = raw_reversal()
        self.assertEqual(sorted(len(r["sweep_Hz"]) for r in raw["runs"]), [20, 23, 25])
        for r in raw["runs"]:
            self.assertGreater(r["background_Hz"], 44)
            self.assertLess(r["radial_rms_nm_s"], 2)
