"""Protect the archive boundary and do not infer equality from a printed percentage."""
import unittest
from .register_profile import describe, profile
from .validation import historical


class RegisterProfile(unittest.TestCase):
    def test_separate_preparations(self):
        by = profile()["preparations"]
        self.assertEqual(set(by), {"ideal", "stage-survival"})
        for result in by.values():
            self.assertEqual(result["verdicts"], {"PASS/PASS":132, "GAP/GAP":83,
                             "GAP/PASS":33, "PASS/GAP":13})
            self.assertEqual(result["cases"], 261)

    def test_no_silent_duplicates_or_pooled_replays(self):
        rows = historical("ideal")
        for extra in (rows[0], dict(rows[0], case="extra", preparation="stage-survival")):
            with self.assertRaises(ValueError):
                describe(rows+[extra])

    def test_missing_fields_and_tiny_differences(self):
        base = historical("ideal")[0]
        a = dict(base, hajduch_verdict="PASS", reference_verdict="PASS",
                 model_difference_percent="0", maximum_absolute_model_difference="1e-40")
        b = dict(base, case="other", hajduch_verdict="PASS", reference_verdict="GAP",
                 hajduch_rmse="", reference_rmse="0")
        r = describe([a, b])
        self.assertEqual(r["identical_joint"], [])
        self.assertEqual(r["candidate_only"]["higher_rmse"], [])
        self.assertEqual(r["candidate_only"]["missing_rmse"], ["other"])
        self.assertEqual(r["distinct_source_strings"], 1)
