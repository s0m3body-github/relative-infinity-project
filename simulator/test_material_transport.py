"""Finite bound-matter tests independent of empirical GP-B or MICROSCOPE normalizations."""

import unittest
from fractions import Fraction as F


class BoundMaterial(unittest.TestCase):
    def test_stationary_rotor_and_internal_stress(self):
        from gravity.orbits.geodetic.material import rotor as m

        sample = m.fixture()
        self.assertEqual(sample["max_vertex_impulse"], 0)
        self.assertGreater(sample["energy"], 2)
        self.assertGreater(sample["sheet_spin"], 0)
        self.assertGreater(sample["endpoint_spin"], 0)
        self.assertEqual(
            sample["twist_charge"], sample["endpoint_spin"] + sample["sheet_spin"]
        )
        self.assertNotEqual(sample["endpoint_only_weight"], 1)
        self.assertEqual(sample["full_weight"], 1)
        self.assertGreater(sample["unbound_vertex_impulse"], 0)

    def test_cut_gluing_and_source_work(self):
        from gravity.orbits.geodetic.material import rotor as m

        witness = m.fixture()
        self.assertEqual(witness["charge_jump"], 0)
        self.assertEqual(witness["boost_error"], 0)
        self.assertEqual(witness["intrinsic_spin_frame_error"], 0)
        self.assertEqual(witness["glued_vertex_impulse"], 0)
        self.assertEqual(witness["metric_work_error"], 0)
        self.assertEqual(witness["spatial_trace_on_shell"], 0)
        self.assertGreater(witness["open_cut_flux"], 0)
        self.assertEqual(
            witness["unequal_source_impulse"], witness["unbound_vertex_impulse"]
        )

    def test_curved_holonomy_from_the_orbital_angular_momentum(self):
        from math import pi

        from gravity.orbits.geodetic.material.orbit import angle_bounds, circuit

        a = circuit(0.12, 24)
        b = circuit(0.12, 96)
        self.assertGreater(a["material_angle_deg"], 72)
        self.assertLess(
            abs(b["material_angle_deg"] - 72), abs(a["material_angle_deg"] - 72) / 15
        )
        self.assertLess(abs(b["constituent_charge_error"]), 1.0e-10)
        lo, hi = angle_bounds(F(3, 25), 96)
        self.assertLessEqual(float(lo), b["material_angle_deg"] * pi / 180 + 1e-12)
        self.assertLessEqual(b["material_angle_deg"] * pi / 180 - 1e-12, float(hi))
        self.assertLess(hi - lo, F(1, 10**15))
        self.assertEqual(angle_bounds(F(0), 96, flat_reference=True), (0, 0))

    def test_finite_size_tidal_torque(self):
        from gravity.orbits.geodetic.material.tides import tidal_torque

        field = ((2, 0, 0), (0, -1, 0), (0, 0, -1))
        self.assertEqual(
            tidal_torque(field, [(1, (1, 1, 0)), (1, (-1, -1, 0))]), (0, 0, -6)
        )
        self.assertEqual(
            tidal_torque(field, [(1, (1, -1, 0)), (1, (-1, 1, 0))]), (0, 0, 6)
        )

    def test_external_quadrupole_field_is_a_vacuum_tide(self):
        from gravity.orbits.geodetic.material.tides import zonal_hessian

        axis = (0, 0, 1)
        self.assertEqual(zonal_hessian(axis, axis), ((6, 0, 0), (0, 6, 0), (0, 0, -12)))
        tidal = zonal_hessian((F(1, 3), F(2, 3), F(2, 3)), (F(3, 5), 0, F(4, 5)))
        self.assertEqual(sum(tidal[i][i] for i in range(3)), 0)

    def test_segment_archive_and_controls(self):
        from gravity.orbits.geodetic.material.records import free_fall

        r = free_fall()
        self.assertEqual(r["status"], "PASS")
        self.assertEqual(len(r["comparison"]["points"]), 1)
        self.assertAlmostEqual(
            r["comparison"]["points"][0]["hajduch_minus_observed"], 1.5
        )
        self.assertEqual(r["segments"]["SUEP"]["count"], 19)
        self.assertEqual(r["segments"]["SUREF"]["count"], 13)
        self.assertEqual(r["reference_pair"]["estimate"], 0)
        self.assertEqual(r["proof_masses_kg"], {"outer": 0.300939, "inner": 0.401706})
        self.assertEqual(r["proof_mass_weight_over_inertia"], [1.0, 1.0])

        self.assertAlmostEqual(
            r["electromagnetic_sensitivity"]["earth_gain"], 7.74866e-13, delta=1.0e-18
        )
        self.assertGreater(
            r["segments"]["SUREF"]["fits"]["z_adam"]["chi2_about_mean"], 150
        )

    def test_collapsed_monopole_metric_and_boost(self):
        from gravity.orbits.geodetic.material.records import monopole_ratio

        self.assertEqual(monopole_ratio(F(300939, 1000000)), 1)
        self.assertEqual(monopole_ratio(F(401706, 1000000)), 1)

    def test_equal_clock_readings_can_hide_unequal_material_work(self):
        from gravity.orbits.geodetic.material.study import clock_and_work

        ordinary = clock_and_work(3, F(1, 5), 0, F(101, 100))
        shifted = clock_and_work(2, F(1, 5), F(1, 10), F(101, 100))
        self.assertEqual(ordinary["coordinate_gaps"], shifted["coordinate_gaps"])
        self.assertEqual(shifted["coordinate_gaps"], (F(1, 5), F(101, 500)))
        self.assertEqual(ordinary["finite_work_ratio"], 1)
        self.assertEqual(shifted["finite_work_ratio"], F(2101, 2000))
        self.assertEqual(shifted["local_weight_ratio"], F(21, 20))

    def test_complete_rotor_in_a_vacuum_tide(self):
        from gravity.orbits.geodetic.material.tides import response

        positive = response()
        negative = response(sine=F(-4, 5))
        small = response(radius=F(1, 2))
        for r in (positive, negative, small):
            self.assertEqual(r["acceleration"], r["gradient"])
        z = positive["torque"][2]
        self.assertEqual(z, -F(1206967200461, 651236722500))
        self.assertEqual(negative["torque"][2], -z)
        self.assertEqual(small["torque"][2], z / 4)
        aligned = response(cosine=1, sine=0)["tidal_action_per_time"]
        perpendicular = response(cosine=0, sine=1)["tidal_action_per_time"]
        self.assertEqual(z, -2 * F(3, 5) * F(4, 5) * (aligned - perpendicular))

    def test_curved_material_endpoint_evolution(self):
        from gravity.orbits.geodetic.material.curved_step import evolve
        from gravity.orbits.geodetic.material.tides import response

        flat = evolve(0.0)
        self.assertLess(flat["displacement"], 1.0e-11)
        exact = float(response()["torque"][2])
        errors = []
        for strength in (1.0e-3, 1.0e-4):
            positive = evolve(strength)
            negative = evolve(-strength)
            for step in (positive, negative):
                self.assertLess(step["momentum_mismatch"], 1.0e-11)
                self.assertGreater(step["displacement"], 1.0e-5)
            measured = (positive["torque"] - negative["torque"]) / (2 * strength)
            errors.append(abs(measured - exact))
        self.assertLess(errors[1], errors[0] / 75)
        self.assertLess(errors[1], 2.0e-5)
        mirrored = evolve(1.0e-4, sine=-0.8, order=3)
        mirrored_reverse = evolve(-1.0e-4, sine=-0.8, order=3)
        self.assertAlmostEqual(
            (mirrored["torque"] - mirrored_reverse["torque"]) / 2.0e-4, -exact, places=5
        )

    def test_live_material_spin_and_flight_resolution(self):
        from gravity.orbits.geodetic.records import report

        r = report()["material_transport"]
        self.assertEqual(r["angular_momentum_coupling"], 1)
        self.assertLess(abs(r["flat_referenced_flight_mas_year"] + 6608.012927), 0.001)
        self.assertGreater(abs(r["coarse_uncorrected_mas_year"]), 1.0e6)
        self.assertAlmostEqual(
            r["west_east"]["hajduch_minus_observed"], -2.0196, places=3
        )

    def test_stationary_coulomb_levels_in_the_same_metric(self):
        from gravity.orbits.geodetic.material.study import coulomb_levels

        states = coulomb_levels()
        self.assertEqual(states["1s"]["passive_binding"], -F(1, 2))
        self.assertEqual(states["3d"]["passive_binding"], -F(1, 18))
        for r in states.values():
            self.assertEqual(r["stress_trace"], 0)
            self.assertEqual(r["passive_binding"], r["inertial_binding"])
            self.assertNotEqual(r["omit_field_stress"], r["passive_binding"])
