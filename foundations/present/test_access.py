"""An external reset changes the preparation. Changing charts preserves it."""
import io
import json
import unittest
from contextlib import redirect_stdout

from simulator.present.access import laboratory, screen
from simulator.present.__main__ import main


class Access(unittest.TestCase):
    def test_comoving(self):
        for b in (-.9, -.6, 0, .6, .9):
            r = laboratory(b, 0)
            self.assertAlmostEqual(r["portable"], 0)
            self.assertAlmostEqual(r["privileged"], b)
            self.assertAlmostEqual(r["return"], 1.)
            self.assertAlmostEqual(r["mimic"], b)

    def test_against_relative_speed(self):
        for b in (-.9, -.6, 0, .6, .9):
            r = laboratory(b, .6)
            self.assertAlmostEqual(r["portable"], .6)
            self.assertAlmostEqual(r["privileged"], (.6+b)/(1+.6*b))
            self.assertAlmostEqual(r["hits"][0]["lab"][0], .25)
            self.assertAlmostEqual(r["hits"][1]["lab"][0], 1)
            self.assertAlmostEqual(r["hits"][1]["train"][0], .5)
            self.assertLess(r["error"], 1e-10)
        self.assertRaises(ValueError, laboratory, 1, 0)

    def test_lithium(self):
        z = screen()
        self.assertTrue(z["matched"]["passes"])
        self.assertFalse(z["unequal"]["passes"])
        self.assertLess(z["interval"][0], 1.)
        self.assertGreater(z["interval"][1], 1.)

    def test_cli(self):
        cases = [("train", "--now", ".25"), ("train", "--frame", "-.6"),
                 ("orders",), ("capacity",), ("lab", "--boost", ".6")]
        for case in cases:
            with redirect_stdout(io.StringIO()) as out:
                main(list(case))
            report = json.loads(out.getvalue())
            if "--now" in case:
                self.assertEqual(report["observer"], {})
                self.assertIsNotNone(report["inspector"]["walls"]["-1"]["latch"])
            self.assertTrue(report)
