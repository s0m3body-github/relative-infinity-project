"""Adverse controls for the two archives and the sign reduction."""
from copy import deepcopy
import unittest
from . import clock_sign_audit as audit


class SignAudit(unittest.TestCase):
    def test_require_the_whole_integer_cover(self):
        old = audit.results("clock_bounds")
        reported = audit.cells(old)
        self.assertEqual(len(reported), 64)
        altered = deepcopy(old)
        altered["cells-3"]["thousandths"].pop("27")
        self.assertRaises(ValueError, audit.cells, altered)
        altered = deepcopy(old)
        altered["cells-0"]["thousandths"]["0"][0] += 1
        self.assertRaises(ValueError, audit.verify_cells, altered, 0, 1)
        altered = deepcopy(old)
        altered["cells-6"]["thousandths"]["48"][1] = 0
        self.assertRaises(ValueError, audit.cells, altered)

    def test_tone_handoff(self):
        archive = audit.results("clock_bounds")["two-tones"]["rows"]
        self.assertAlmostEqual(audit.tones(archive)["halving"], 16.34, delta=.01)
        altered = deepcopy(archive)
        altered["0.04"]["contamination"] *= -1
        self.assertRaises(ValueError, audit.tones, altered)
        altered = deepcopy(archive)
        altered["0.005"]["resolved"] = True
        self.assertRaises(ValueError, audit.tones, altered)

    def test_elementary_bounds(self):
        self.assertEqual(audit.identities()["points"], 151)
