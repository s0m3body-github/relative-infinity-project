"""Preserve the original detector calibration in the two free-divisor examples."""

import json
import unittest

import numpy as np

from . import dual_transfer as dt


class Transfer(unittest.TestCase):
    def test_polarization_at_16_5(self):
        rows = [
            dict(channel=c, angle=20) for c in ("lam", "real", "imag", "two_s", "two_p")
        ]
        a = dt.early_counts(rows, [0.5, -0.1, 0.2, 0.9, 0.8])
        np.testing.assert_allclose(a[:, 0], [0.4, -0.08, 0.16, 0.9, 0.8])
        np.testing.assert_allclose(a[:, 1], [0.8, 0.8, 0.8, 1, 1])

    def test_pool(self):
        mix = [(1, 0.75), (2, 0.25)]
        counts = dt.combine(mix, {1: {"x": [1, 2]}, 2: {"x": [8, 10]}}, "x")
        np.testing.assert_allclose(counts, [2.75, 4])
        self.assertNotAlmostEqual(counts[0] / counts[1], 0.75 * 0.5 + 0.25 * 0.8)
        with self.assertRaises(ValueError):
            dt.combine([(1, 1.1), (2, -0.1)], {1: {"x": 1}, 2: {"x": 2}}, "x")

    def test_archived(self):
        path = dt.da.sw.RECORD.with_name("hydrogen-dual-transfer.json")
        if not path.is_file():
            self.skipTest("Needs archived node runs")
        receipt = json.loads(path.read_bytes())
        self.assertEqual(
            receipt["mixture"], dt.sha(path.with_name("hydrogen-dual-mixture.json"))
        )
        s = receipt["results"]["shape"]
        for key, scores in [("shape", (21, 22)), ("shape-with50", (22, 23))]:
            t = receipt["results"][key]
            for n, expected in zip((34, 36), scores, strict=True):
                self.assertEqual(
                    t["widths"][f"{n}-0.025"]["folded"]["priority"]["passes"], expected
                )
                self.assertEqual(t["beams"][f"{n}-54"]["priority"]["passes"], 10)
                for e in (57, 77, 107, 147, 197):
                    for field in ("rev", "combined"):
                        self.assertLess(abs(t["beams"][f"{n}-{e}"][field]), 2)
        for n, k in [(34, 56), (36, 57)]:
            beams = s["beams"]
            self.assertEqual(beams[f"{n}-54.4"]["priority"]["passes"], k)
            self.assertEqual(beams[f"{n}-50"]["priority"]["passes"], 28)
            self.assertEqual(beams[f"{n}-100"]["training_passes"], 25)
            self.assertLess(beams[f"{n}-54.4"]["signed"][96], -1)
            for w in ("0.01", "0.025"):
                t = s["widths"][f"{n}-{w}"]
                a = dt.da.ea.fold(
                    np.array(t["left"]),
                    np.array(beams[f"{n}-54.4"]["counts"]),
                    np.array(t["right"]),
                )
                np.testing.assert_allclose(
                    a, t["folded"]["counts"], rtol=0.0, atol=1e-12
                )
