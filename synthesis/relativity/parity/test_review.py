import unittest
from . import review as r, verify
import numpy as np


class Review(unittest.TestCase):
    def test_digest_and_parents(self):
        self.assertEqual(set(verify.DIGESTS), set(verify.STUDIES))
        self.assertEqual(sum(v["jobs"] for v in verify.STUDIES.values()), 2237)
        with self.assertRaises(ValueError):
            verify.same({"z": {"tail": 0.1}}, {"z": {"tail": 0.1 + 1e-14}})
        with self.assertRaises(ValueError):
            verify.same({"a": 1}, {"a": True})

    def test_conditional(self):
        rng = np.random.default_rng(42)
        errors = rng.normal(size=(1024, 5))
        errors[:, 4] += 1.7 * errors[:, 0]
        y = np.array([1.0, -0.3, 2.0, 0.0, 1.7])
        z = r.deletion(y, errors, [1, 4])
        self.assertAlmostEqual(
            z["retained"]["square"] + z["conditional"]["square"], z["full"]["square"]
        )
        self.assertLess(abs(z["conditional_mas"][1]), 0.3)

    def test_calibrations(self):
        data = r.apertures(r.binary.survey())
        self.assertEqual(len(data), 10)
        self.assertEqual(
            [k for k, t in data.items() if t["linked"] and t["common_spin"]], ["wide"]
        )
        self.assertAlmostEqual(data["wide"]["common_spin"][0], 0.067836, places=5)
        self.assertIsNone(data["roche"]["rates"]["gr"]["spin"])

    def test_clock_scale(self):
        z = r.clocks_review(dict(tests={"proper": r.clocks.suite("proper")}))
        a, b = z["scale_tests"]
        self.assertEqual(sum(x["supported"] for x in a["individual"]), 6)
        self.assertTrue(all(x["supported"] for x in b["individual"]))
        self.assertGreater(b["lower"]["minimum"], b["upper"]["maximum"])

    def test_edge(self):
        samples = {
            k: dict(separate=True, n=1, mse=v, opposite=v)
            for k, v in [("AA-JC-SM", 9.0), ("AA-AP-SP", 0.5), ("AZ-PV-SP", 0.5)]
        }
        scores = r.influence(dict(triangles=samples, held=3, mse=10 / 3))
        self.assertAlmostEqual(scores["fraction_on_JC_SM"], 0.9)
        self.assertEqual(scores["without_both"]["n"], 1)
