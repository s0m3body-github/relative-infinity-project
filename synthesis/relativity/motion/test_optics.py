import json
import unittest
import numpy as np
from . import optics as o


class Optics(unittest.TestCase):
    def test_archived(self):
        fit = o.fit(5, "cut", "roche", 0)
        old = json.loads((o.binary.RESULTS / "held-cycles.json").read_text())["fits"][
            "roche/free"
        ]
        self.assertEqual((fit["training"], len(fit["rows"])), (533, 157))
        self.assertAlmostEqual(
            fit["solution"]["k2"], old["calibration"]["k2"], delta=0.02
        )
        self.assertAlmostEqual(
            sum(x["square5"] for x in fit["rows"]), old["held_chi2"], delta=0.02
        )
        self.assertIsNone(o.derive(fit["solution"])["common_spin"])

    def test_no_leakage(self):
        for quality in o.QUALITY:
            rows = []
            for fold in range(4):
                z, held, common = o.prepare(7, quality, fold)
                self.assertFalse(any(z.use & held))
                rows.extend(z.names[held])
                self.assertTrue(all(common <= held))
            self.assertEqual(len(set(rows)), 690 if quality == "cut" else 691)

    def test_correlated(self):
        t = o.noise(2, 1, np.array([1, 1, 7, 9, 9]))
        self.assertEqual(t[0][0], t[0][1])
        self.assertEqual(t[0][3], t[0][4])
        self.assertEqual(t[1], o.noise(2, 1, np.array([1, 7, 9]))[1])
        with self.assertRaises(ValueError):
            o.combine([], False)
