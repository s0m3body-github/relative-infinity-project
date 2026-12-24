"""Reproduce the two-angle hit and check its independent detector and width controls."""

import unittest

import numpy as np

from . import echo_audit as ea


class Audit(unittest.TestCase):
    def test_pool_before_ratio(self):
        counts = [
            np.array([[1.0, 2.0]]),
            np.array([[4.0, 4.0]]),
            np.array([[2.0, 8.0]]),
        ]
        x = ea.fold(*counts)
        self.assertAlmostEqual(x[0, 0] / x[0, 1], 11 / 18)
        with self.assertRaises(ValueError):
            ea.fold(*[np.zeros((2, 2))] * 3)

    def test_reconstruct(self):
        if not ea.sw.LOCAL.is_dir():
            self.skipTest("Needs full input set")
        m = ea.sw.Model(ea.sw.LOCAL)
        y = ea.replay(m, None, "34-54.4", 4796, 0.017009489613042484)
        self.assertAlmostEqual(y["prediction"][96], 0.41446, places=5)
        self.assertAlmostEqual(y["prediction"][68], 2.02458, places=5)
        self.assertEqual(y["priority"]["passes"], 33)
        self.assertGreater(y["signed"][15], 1)
        self.assertLess(y["signed"][8], -1)
        self.assertGreater(y["james_signed"], 2)
        self.assertLess(y["erased"]["prediction"][96], 0.32)
        self.assertLess(y["integral_change"], 1e-8)
        self.assertLess(y["flux_defect"], 1e-8)

    def test_isolate_wave(self):
        if not ea.sw.LOCAL.is_dir():
            self.skipTest("Needs packet data")
        det = ea.et.search.Detector(ea.sw.LOCAL, None, 34, 54.4)
        res = ea.sensitivity(det, ea.HIT, 0.017009489613042484)
        self.assertAlmostEqual(res["all"]["ratio"], 2.02458, places=5)
        self.assertAlmostEqual(res["all"]["s"] / res["all"]["p"], res["all"]["ratio"])
        self.assertAlmostEqual(
            res["none"]["ratio"], res["none"]["s"] / res["none"]["p"]
        )
        self.assertGreater(abs(res["all"]["ratio"] - res["without_3"]["ratio"]), 0.0001)

    def test_receipt_requires_complete_pairs(self):
        data = {
            "n": 34,
            "result": {"matches": 0, "per_spin": 993280, "pairs": 986605158400},
        }
        self.assertEqual(ea.verify_pair(data, 34)["matches"], 0)
        data["result"]["pairs"] -= 1
        with self.assertRaises(ValueError):
            ea.verify_pair(data, 34)

    def test_archived_joint_energy_limits(self):
        import json

        path = ea.sw.RECORD.with_name("hydrogen-storage-mixtures.json")
        if not path.is_file():
            self.skipTest("Needs archived beam calculations")
        rows = json.loads(ea.sw.RECORD.read_bytes())["interior"]["measurements"]["54.4"]
        widths = json.loads(path.read_bytes())["widths"]
        # First boundary reached as the total side weight grows from zero.
        for key, expected in [
            ("signed-full", (0.00332422, 65)),
            ("delayed-full", (0.03457682, 65)),
            ("no_store-full", (0.12417968, 65)),
            ("slow_links-full", (0.02637903, 67)),
        ]:
            edges = []
            for n in (34, 36):
                run = widths[f"wide-{n}-0.025"][key]
                b = np.array([run[t]["counts"] for t in ("left", "center", "right")])
                np.testing.assert_allclose(
                    ea.read(rows, ea.fold(*b))["prediction"],
                    run["pooled"]["prediction"],
                    atol=1e-12,
                    rtol=0.0,
                )
                self.assertTrue(np.all(b[:, :, 1] > 0))
                for i, row in enumerate(rows):
                    if not row["priority"]:
                        continue
                    for sign, edge in ((1, "lower"), (-1, "upper")):
                        v = sign * (b[:, i, 0] - row[edge] * b[:, i, 1])
                        self.assertGreater(v[1], 0)
                        side = (v[0] + v[2]) / 2
                        if side < 0:
                            edges.append((v[1] / (v[1] - side), i, n, edge))
            first = min(edges)
            self.assertAlmostEqual(first[0], expected[0], places=7)
            self.assertEqual(first[1:], (expected[1], 36, "lower"))
