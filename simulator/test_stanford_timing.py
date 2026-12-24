"""The two entrances of the common Bragg splitter and the independent tungsten controls."""

import unittest

from foundations.five_dimensional_model.clock_and_fall.ring import phase
from foundations.five_dimensional_model.clock_and_fall.ring.timing import trajectories


class StanfordTiming(unittest.TestCase):
    def test_two_input_ports_share_the_outgoing_momenta(self):
        for order in (4, 52):
            slow, fast = phase.bragg_outputs(0, order), phase.bragg_outputs(2, order)
            self.assertEqual(slow, fast)
            self.assertEqual(slow[1] - slow[0], order)
        with self.assertRaises(ValueError):
            phase.bragg_outputs(1, 52)

    def test_common_momentum_removes_spurious_reference_cloud_drift(self):
        self.assertAlmostEqual(2*phase.T*2*phase.RECOIL, .01930, places=5)
        for _, _, _, separation in phase.time_samples(.043118634, 16):
            self.assertEqual(separation, .24)
        fixed = phase.arm_phases(.043118634, panels=32)
        self.assertAlmostEqual(fixed[1], .090048, places=6)
        self.assertGreater(fixed[1], phase.arm_phases(.043118634, relative_speed=2*phase.RECOIL)[1])

    def test_local_field_work_selects_the_phase_for_each_occupied_arm(self):
        from fractions import Fraction as F
        from foundations.five_dimensional_model.clock_and_fall.ring.timing.population import field_interaction
        # Fixed potentials at both ends. Each interior charge solves L phi = -charge.
        source = (0, F(-3,4), F(-1,2), F(-1,4), 0)
        upper = (0, F(-1,2), -1, F(-1,2), 0)
        lower = (0, F(-1,4), F(-1,2), F(-3,4), 0)
        edges = [(i,i+1,1) for i in range(4)]
        for arm, node in [(upper,2), (lower,3)]:
            laplacian = [2*arm[i]-arm[i-1]-arm[i+1] for i in (1,2,3)]
            self.assertEqual(laplacian, [-int(i==node) for i in (1,2,3)])
            self.assertEqual(field_interaction(edges, source, arm), source[node])
        self.assertEqual(field_interaction(edges, source, upper)-field_interaction(edges, source, lower), F(-1,4))

    def test_literal_closest_approach_sets_the_distance_to_nearest_source_material(self):
        from math import cos, hypot, radians, sin
        x = trajectories.offset_for_clearance(.075, phase.INNER)
        angle = radians(85)
        self.assertLess(x, 0.)
        self.assertAlmostEqual(hypot(phase.INNER*cos(angle)-x, phase.INNER*sin(angle)), .075)
        self.assertAlmostEqual(trajectories.offset_for_clearance(phase.INNER, phase.INNER), 0.)
        for z in (-.11, 0, .027, 1.4):
            self.assertAlmostEqual(trajectories.sector(0)(z), phase.sector_kernel(z), places=8)

    def test_supplement_separates_timing_and_transverse_distance(self):
        from foundations.five_dimensional_model.clock_and_fall.ring.timing import trace
        report = trace.diagnose()
        self.assertTrue(report['fixed_wire_timing']['excluded'])
        self.assertGreater(report['fixed_wire_timing']['minimum_separation_rad'], .008)
        self.assertTrue(.12 < report['apex_delay_s'] < .16)
        self.assertTrue(.073 < report['wire_radius_m'] < .081)
        self.assertGreater(report['effective_baseline_m'], .25)
        self.assertLess(report['effective_baseline_m'], .29)
        self.assertLess(report['held_out_lower_lower_rms_rad'], .006)
        self.assertEqual(sum(report['holdout_counts'].values()), 2*len(trace.samples())-3)
        self.assertEqual(report['holdout_counts']['lower_lower'], sum(r['cloud']=='lower' for r in trace.samples()))
        self.assertEqual(len(report['figure2_transfer']), 6)

    def test_detector_predicts_both_reserved_population_changes(self):
        from foundations.five_dimensional_model.clock_and_fall.ring.timing import population
        report = population.report()
        self.assertEqual((report['status'],report['standard']['status']), ('PASS','PASS'))
        self.assertEqual(len(report['absolute_phases']), 3)
        self.assertEqual(len(report['comparison']['points']), 2)
        self.assertAlmostEqual(report['slope_rad_per_unit_probability'], -.07, delta=.002)
        self.assertGreater(report['shared_covariance_rad2'], 0.)
        self.assertGreater(report['alternative_joint_chi2'], 50)
        floor = report['alternative_min_abs_z_any_correlation']
        self.assertAlmostEqual(floor[0], 6.0944, delta=.002)
        self.assertLess(floor[1], .2)
        self.assertLess(report['metrics']['joint_chi2'], 5.9915)
        for p in (.25,.5,.75):
            self.assertAlmostEqual(population.fringe_phase(p,-.263,.084), -.347)
        with self.assertRaises(ValueError):
            population.fringe_phase(0,0,1)

    def test_corrected_cases_keep_the_original_measurements_and_errors(self):
        from foundations.five_dimensional_model.clock_and_fall.ring import records
        for old,new in ((records.wide(),records.bragg_wide()), (records.narrow(),records.bragg_narrow()),
                        (records.beyond(),records.bragg_beyond())):
            self.assertEqual(old['criterion'],new['criterion'])
            self.assertEqual(new['calibration']['relative_speed_m_s'],0.)
            self.assertEqual(len(new['individual_runs']),9)
            for a,b in zip(old['comparison']['points'],new['comparison']['points'],strict=True):
                for key in ('setting','observed','observed_se','standard','standard_band'):
                    self.assertEqual(a[key],b[key])
        self.assertTrue(records.bragg_narrow()['bounded_position_control']['candidate_excluded'])
        upper = records.bragg_narrow()['comparison']['points'][-2]
        self.assertEqual(upper['setting'], '+0.089483193 m upper')
        self.assertGreater(upper['hajduch_z'], 2.3)
        self.assertLess(upper['standard_z'], 1.1)

    def test_one_transverse_position_cannot_explain_both_reference_passing_readings(self):
        from foundations.five_dimensional_model.clock_and_fall.ring.timing import survey
        cert = survey.two_readings()
        self.assertTrue(cert['candidate_excluded'])
        self.assertTrue(cert['reference_inside'])
        self.assertGreater(cert['minimum_excess_rad'], .003)
        self.assertGreater(cert['minimum_worst_statistical_pull'], 2.2)
        self.assertLess(cert['offset_interval_m'][0], -.026)
        self.assertAlmostEqual(cert['seven_cm_offset_m'], -.0117121, places=6)
        self.assertGreater(cert['seven_cm_sigma'][0], 4)
        self.assertLess(cert['seven_cm_sigma'][1], 2)
        from foundations.five_dimensional_model.clock_and_fall.ring import records
        from simulator import parity
        result = records.bragg_narrow()
        self.assertEqual(result['common_transverse_position'], cert)
        self.assertEqual([x[1:] for x in parity.alternate_controls(result)], [(False,True), (False,True)])
