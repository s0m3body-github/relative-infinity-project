import unittest

from . import mechanics, polynomial


class Review(unittest.TestCase):
    def test_derivation(self):
        report = polynomial.verify()
        self.assertTrue(all(report["identities"].values()))
        self.assertTrue(all(report["mutants"].values()))

    def test_strict_endpoints_and_prefixes(self):
        self.assertEqual(mechanics.counts(128)["states"], 486)
        self.assertEqual(mechanics.counts(1024)["starts"], 353)
        self.assertFalse(mechanics.inside(4_00000 + 1_041074, 1, 1_041074))
        self.assertEqual(mechanics.suffixes(128, 1041074)["distinct"], 486)

    def test_critical_and_free_continuation(self):
        sample = mechanics.contact_control()
        self.assertLess(sample["critical_error"], 1e-7)
        self.assertTrue(sample["passed"])
        self.assertTrue(sample["reflected"])

    def test_independent_minima(self):
        self.assertEqual(
            mechanics.bank(128, 128)["counts"],
            [[5, 5, 3, 1, 1, 1, 1], [5, 5, 3, 2, 1, 1, 1]],
        )
