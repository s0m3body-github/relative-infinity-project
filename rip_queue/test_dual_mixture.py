"""One common lottery, with every ratio formed after accumulating counts."""

import json
import unittest

import numpy as np

from . import dual_mixture as dm


class Mixture(unittest.TestCase):
    def test_scale_elimination(self):
        labels = [
            (
                54.4,
                34,
                j,
                dict(
                    angle=angle,
                    channel="p_over_Q",
                    priority=True,
                    lower=lo,
                    upper=hi,
                    observed=(lo + hi) / 2,
                ),
            )
            for j, (angle, lo, hi) in enumerate([(20, 2, 4), (70, 1, 2), (90, 1, 3)])
        ]
        p = np.array([[10, 4, 6], [1, 2, 2], [4, 1, 6]], dtype=float)
        cnt = np.stack((p, np.full_like(p, 40)), axis=-1)
        v, rows = dm.shape_panel(cnt, labels, 34)
        self.assertEqual(len(rows), 3)
        m = dm.margins(v, [r[-1] for r in rows])
        for w in (np.eye(3)[0], np.eye(3)[1], np.eye(3)[2], np.ones(3) / 3):
            low = max((w @ p) / [4, 2, 3])
            high = min((w @ p) / [2, 1, 1])
            self.assertEqual(low <= high, min(w @ m) >= -1e-14)
        q = dm.scale_window(cnt[0], labels, 34)
        np.testing.assert_allclose(q["divisor"], [2.5, 4.0])
        np.testing.assert_allclose(q["relative"], [0.0625, 0.1])
        more = labels + [(e, 36, j, r) for e, _, j, r in labels]
        z = np.concatenate((cnt, 2 * cnt), axis=1)
        together, both = dm.shape_panel(z, more, None)
        self.assertEqual(len(both), 15)
        self.assertLess(dm.margins(together, [r[-1] for r in both])[0].min(), 0)

    def test_linear_separation(self):
        for gain in (0.4, -0.01):
            a = np.array([[1.0, -1.0], [-1.0, 1.0]]) + gain
            b = dm.solve(a)
            if gain > 0:
                x = np.array(b["weights"])
                self.assertGreater(min(x[:, 1] @ a[x[:, 0].astype(int)]), 0.0)
            else:
                self.assertLess(max(a @ b["separator"]), 0.0)

    def test_counts(self):
        x = np.array([[[1.0, 5.0]], [[5.0, 10.0]]])
        rows = [{"lower": 0.39, "upper": 0.41}]
        a = dm.margins(x, rows)
        self.assertTrue(np.all(a.mean(axis=0) > 0))
        self.assertFalse(np.any(np.all(a > 0, axis=1)))

    def test_archived_lotteries(self):
        path = dm.ds.sw.RECORD.with_name("hydrogen-dual-mixture.json")
        if not path.is_file():
            self.skipTest("Needs archived node runs")
        receipt = json.loads(path.read_bytes())
        audit = json.loads(path.with_name("hydrogen-dual.json").read_bytes())
        self.assertEqual(receipt["digest"], audit["shards_sha"])
        trained = audit["search"]["coupled"]
        self.assertEqual(receipt["size"], trained["size"] - trained["zero"] + 1)
        cases = receipt["cases"]
        labels = dm.panel(dm.ds.rows())
        self.assertLess(cases["shared-divisor"]["maximum"], -0.03)
        self.assertEqual(len(cases["shared-divisor"]["labels"]), 194)
        self.assertEqual(len(cases["shape"]["labels"]), 130)
        for key in ("shape", "shape-with50"):
            t = cases[key]
            self.assertAlmostEqual(sum(w for _, w in t["weights"]), 1.0)
            self.assertGreater(min(w for _, w in t["weights"]), 0.0)
            self.assertLess(max(map(abs, t["signed"])), 1.0)
            windows = [
                dm.scale_window(np.array(t["original_counts"]), labels, n)["divisor"]
                for n in (34, 36)
            ]
            self.assertLess(windows[0][1], windows[1][0])
        gate = cases["eight"]
        self.assertAlmostEqual(sum(w for _, w in gate["weights"]), 1.0)
        self.assertEqual([gate["passes"][f"{n}-54.4"] for n in (34, 36)], [36, 37])
        for k, (e, n, j, r) in enumerate(labels):
            if e == 54.4 and j in dm.ds.GATE:
                self.assertLessEqual(abs(gate["signed"][k]), 1)
        for n in (34, 36):
            witness = cases[f"inner-{n}"]
            self.assertLess(witness["maximum"], -1e-5)
            for e, m, j, edge, weight in witness["edges"]:
                self.assertEqual((e, m), (54.4, n))
                self.assertGreater(weight, 0)
                self.assertIn(dm.ds.rows()["54.4"][j]["angle"], range(20, 121))
            shape = cases[f"shape-{n}"]
            pooled = np.array(shape["original_counts"])
            bounds = dm.scale_window(pooled, labels, n)
            np.testing.assert_allclose(
                bounds["divisor"], shape["windows"][str(n)]["divisor"]
            )
            self.assertFalse(bounds["relative"][0] <= 1 <= bounds["relative"][1])
            divisor = np.mean(bounds["divisor"])
            for (p, q), (e, m, j, r) in zip(pooled, labels, strict=True):
                if (
                    e == 54.4
                    and m == n
                    and r["priority"]
                    and 20 <= (r["angle"] or 0) <= 120
                ):
                    y = p / (divisor if r["channel"] == "p_over_Q" else q)
                    self.assertLessEqual(r["lower"], y)
                    self.assertLessEqual(y, r["upper"])
