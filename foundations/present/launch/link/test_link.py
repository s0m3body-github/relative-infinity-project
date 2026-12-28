"""Comparisons fixed before evolving the clocks."""
import unittest
from .link_study import turn, distinguish, compare, evaluate


class LinkTest(unittest.TestCase):
    def test_equal_input(self):
        self.assertEqual(turn(96, 0), turn(96, 1))
        self.assertEqual(turn(90, 0), turn(90, 16))
        self.assertEqual(len({turn(90, m) for m in range(16)}), 16)

    def test_record_sensitivity(self):
        reports = [[0., 0.], [1e-7, 0.002], [1., 0.]]
        self.assertEqual(distinguish(reports, 1)["collisions"], [[0, 1]])
        self.assertEqual(distinguish(reports, 2)["collisions"], [])

    def test_hidden_and_causal(self):
        a,b = [evaluate(f"8_1_56_90_{m}_blind") for m in (0,1)]
        self.assertEqual(a["receive"], b["receive"])
        a,b = [evaluate(f"8_1_56_90_{m}_live") for m in (0,1)]
        result = compare(a,b)
        self.assertEqual(result["early"], 0.)
        self.assertGreater(abs(result["middle"][1]), 1e-6)
        self.assertGreater(a["final"]["wave_energy"], 0.)
        self.assertNotEqual(a["final"]["recoil"], 0.)

    def test_leapfrog(self):
        row = evaluate("8_2_56_90_0_live")
        self.assertLess(row["drift"][1], 1e-9)
