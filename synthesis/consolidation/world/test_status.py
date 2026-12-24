"""Guard the distinction between a range match and a central prediction."""
import unittest

from . import status


class Status(unittest.TestCase):
    def test_signed_limits_and_the_two_predictions(self):
        point = dict(observed=-10., reduced=-12., standard=-7.)
        result = status.central([point], [-12., -8.])
        self.assertTrue(result["reduced"]["inside"])
        self.assertFalse(result["standard"]["inside"])
        self.assertEqual(result["reduced"]["residuals"], [-2.])
        self.assertEqual(result["standard"]["residuals"], [3.])

    def test_shared_rate_required(self):
        point = dict(observed=-10., reduced=-12., standard=-11.)
        with self.assertRaises(ValueError):
            status.central([point, dict(point, reduced=-9.)], [-12., -8.])

    def test_repeated_reductions_and_shared_misses(self):
        rates = status.derivatives(status.r.archive("edition")["readings"])
        self.assertFalse(rates["j1012-load-epta"]["range"]["standard"])
        self.assertTrue(rates["j1012-load-vlbi"]["central"]["standard"]["inside"])
        survey = rates["j0651-quarter-stellar-clock"]
        self.assertTrue(survey["range"]["reduced"])
        self.assertFalse(survey["central"]["reduced"]["inside"])
        self.assertEqual(len(rates["j1738-directional-radiation"]["points"]), 2)
        self.assertEqual(rates["j1757-crossing-delay"]["band"], [-5286., -5278.])

    def test_element_symbol_is_not_special_relativity(self):
        self.assertIsNone(status.EXPLICIT.search("Sr/Cs drift"))
        self.assertIsNotNone(status.EXPLICIT.search("Matched weak-field GR orbit"))
