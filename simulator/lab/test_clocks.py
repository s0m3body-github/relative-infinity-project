"""Regression conditions from the ring forecast, before changing any implementation."""
from dataclasses import FrozenInstanceError, replace
from math import nan
import unittest

from .contracts import Beam, Lifetime, Measurement
from .models import comoving, laboratory
from .observation import lifetime, score
from .solvers import gauss, simpson
from .references import time_dilation


class ClockTest(unittest.TestCase):
    beam = Beam(1.418548, .000018, 399.01, .19)
    measured = Measurement(566.7, 2.2, 1.3)

    def test_reference_has_no_measurement_or_solver_input(self):
        ref = time_dilation(self.beam)
        self.assertAlmostEqual(ref.value, 566.01483748)
        self.assertAlmostEqual(score(self.measured, ref).signed, -.68516252)
        with self.assertRaises(FrozenInstanceError):
            self.beam.gamma = 1.0

    def test_shared_preparation_two_physical_laws_two_integrators(self):
        for solver in (simpson, gauss):
            for law, expected, passed in ((comoving, 566.01483748, True),
                                          (laboratory, 240.88766071, False)):
                with self.subTest(solver=solver, law=law):
                    forecast = lifetime(self.beam, law, solver)
                    self.assertAlmostEqual(forecast.value, expected, places=7)
                    self.assertIs(score(self.measured, forecast).passed, passed)
                    self.assertEqual(score(replace(self.measured, value=expected), forecast).passed, True)

    def test_no_boost_and_no_time_dilation(self):
        for law in (comoving, laboratory):
            self.assertAlmostEqual(lifetime(replace(self.beam, gamma=1), law, gauss).value, 399.01)

    def test_no_credit_for_agreeing_wrong_or_unresolved_solvers(self):
        # A constant but misnormalised quadrature can pass a refinement-only gate.
        for fake in (lambda f, n: 1.0, lambda f, n: nan, lambda f, n: 1 + 1/n):
            with self.assertRaises(ArithmeticError):
                lifetime(self.beam, comoving, fake)
        with self.assertRaises(ArithmeticError):
            score(Measurement(1, .5, 0), Lifetime(2, 0, 1e-8))
        with self.assertRaises(ValueError):
            Beam(.9, 0, 1, 0)
