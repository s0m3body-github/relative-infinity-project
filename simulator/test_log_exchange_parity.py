"""Measured consequences of universal rest energy and a spatially resolved clock rate."""

import copy
from math import cos, fsum, radians, sin, sqrt
from fractions import Fraction as F
import unittest

from simulator import parity
from gravity.compact_binary.strong_fall import records
from foundations.five_dimensional_model.clock_and_fall.ring import phase


class LogExchangeParity(unittest.TestCase):
    def test_closed_shell_carries_all_its_energy(self):
        for load in (F(1, 100000), F(1, 5), F(2, 5)):
            for radius in (F(1), F(7, 3)):
                masses = records.log_shell_response(load, radius)
                self.assertEqual(masses['rest'], radius * load)
                self.assertEqual(masses['passive'], masses['rest'])
                self.assertEqual(masses['inertial'], masses['rest'])

    def test_original_lunar_score_and_independent_range_controls(self):
        old, new = records.lunar_report(), records.lunar_log_report()
        self.assertEqual((old['status'], new['status']), ('GAP', 'PASS'))
        self.assertTrue(parity.same_measurement(old, new))
        self.assertEqual(new['later_synodic_range_check'], old['later_synodic_range_check'])
        self.assertEqual(new['metrics']['signed_residual_1e13'], 0.8)
        self.assertEqual(new['trial_interval_1e13'], [0., 0.])
        self.assertEqual(old['later_synodic_range_check']['scalar_amplitude_m'], 104.664)
        for key in ('criterion', 'later_synodic_range_check', 'binding_input'):
            changed = copy.deepcopy(new)
            changed[key] = None
            self.assertFalse(parity.same_measurement(old, changed))

    def test_ring_data_include_both_narrow_controls_and_repeated_runs(self):
        data = phase.readings()
        self.assertEqual(len(data), 9)
        self.assertEqual(len({r.height for r in data}), 6)
        upper1, upper2 = data[-2].upper, data[-1].upper
        error1, error2 = data[-2].upper_error, data[-1].upper_error
        self.assertGreater((upper1-upper2)/(error1+error2), 2.4)
        self.assertAlmostEqual(upper1, 0.4012885)
        groups = phase.reductions(data)
        for group, target, uncertainty in zip(groups[-2:], (-.125, -.182), (.024, .028)):
            self.assertAlmostEqual(group['beyond'], target, delta=.002)
            self.assertAlmostEqual(group['beyond_error'], uncertainty, delta=.001)
            self.assertGreater(abs(group['beyond']) / group['beyond_error'], 5.)

    def test_finite_phase_uses_both_arms_and_converges(self):
        for height in (.043118634, .089483193):
            few = phase.arm_phases(height, panels=16)
            many = phase.arm_phases(height, panels=32)
            self.assertEqual(len(many), 3)
            for a, b in zip(few, many):
                self.assertAlmostEqual(a, b, delta=0.00005)
            self.assertLess(many[0] - (many[1]+many[2])/2, -.06)
            linear = phase.arm_phases(height, panels=8, potential=lambda z: 2+z)
            self.assertTrue(all(abs(p) < 1.e-10 for p in linear))

    def test_scoring_retains_the_passing_wide_phase_and_adverse_remainder(self):
        from foundations.five_dimensional_model.clock_and_fall.ring import records as ring
        wide, beyond = ring.wide(), ring.beyond()
        self.assertEqual((wide['status'], wide['standard']['status']), ('PASS', 'PASS'))
        self.assertEqual((beyond['status'], beyond['standard']['status']), ('GAP', 'GAP'))
        self.assertEqual(len(wide['individual_runs']), 9)
        point = beyond['comparison']['points'][-2]
        self.assertLess(point['hajduch_z'], -3.)
        self.assertLess(point['standard_z'], -3.)
        self.assertGreater(wide['shared_position_chi2'], 10.)
        self.assertLess(wide['shared_position_chi2'], 12.592)
        narrow = ring.narrow()
        self.assertEqual((narrow['status'], narrow['standard']['status']), ('GAP', 'GAP'))
        self.assertEqual(len(narrow['comparison']['points']), 12)
        upper = narrow['comparison']['points'][-4]
        self.assertAlmostEqual(upper['standard_z'], 2.012, delta=.002)
        self.assertEqual(parity.alternate_controls(narrow)[0][1:], (False, True))

    def test_composite_gauss_bound_covers_the_integrated_phase(self):
        bound = phase.phase_quadrature_bounds(512)
        self.assertTrue(all(0. < b < .00007 for b in bound))
        coarse, fine = [phase.arm_phases(.043118634, panels=n) for n in (256, 512)]
        for a,b,e in zip(coarse, fine, phase.phase_quadrature_bounds(256)):
            self.assertLess(abs(a-b), e)

    def test_one_survey_allowance_for_the_sensitive_narrow_control(self):
        from foundations.five_dimensional_model.clock_and_fall.ring import placement
        from foundations.five_dimensional_model.clock_and_fall.ring import records as ring
        cert = placement.upper_control(phase.INCOMING_DRIFT)
        p = next(p for p in ring.narrow()['comparison']['points'] if p['setting']=='+0.043118634 m upper')
        top = p['observed'] + 2*p['observed_se']
        self.assertLess(p['standard_band'][0], top)
        self.assertGreater(cert['interval_rad'][0], top)
        for sign in (-1, 1):
            value = phase.arm_phases(.043118634+sign*.005, panels=128, relative_speed=phase.INCOMING_DRIFT)[1]
            self.assertLessEqual(abs(value - placement.polynomial(cert, (0,0,sign))), cert['remainder_rad'])

        # Independently integrate the displaced three-dimensional source. These
        # directions exercise the bisector, the reflection plane and mixed powers.
        for direction in ((1, 0, 0), (0, 1, 0), (-1/3, 2/3, -2/3)):
            dx, dy, dz = [.005*v for v in direction]
            angle = radians(85)
            nodes = []
            for r, wr in phase.gauss4(phase.INNER, phase.OUTER, 1):
                for theta, wa in phase.gauss4(-angle, angle, 4):
                    transverse2 = (r*cos(theta)-dx)**2 + (r*sin(theta)-dy)**2
                    for y, wy in phase.gauss4(-phase.HEIGHT/2, phase.HEIGHT/2, 1):
                        nodes.append((transverse2, dz-y, r*wr*wa*wy))
            norm = fsum(w for _,_,w in nodes)

            def displaced(z):
                return fsum(w/sqrt(transverse2+(z+shift)**2)
                            for transverse2,shift,w in nodes)/norm

            actual = phase.arm_phases(.043118634, panels=32, potential=displaced,
                                      relative_speed=phase.INCOMING_DRIFT)[1]
            self.assertLess(abs(actual-placement.polynomial(cert, direction)), cert['remainder_rad'])
            self.assertLessEqual(cert['interval_rad'][0], actual)
            self.assertLessEqual(actual, cert['interval_rad'][1])
