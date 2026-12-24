"""Partial-wave decomposition of the integral with fixed event probabilities."""

import unittest
import numpy as np
from . import causal_sectors as s


class Sectors(unittest.TestCase):
    def test_expansion(self):
        z = np.array([[1j, 1.0], [3j, -1.0]])
        old = np.array([1j, 2.0])
        release = np.array([0.05, 0.1])
        a = s.expand(old, z, release)
        np.testing.assert_allclose(
            a.sum(axis=0), np.mean(abs(old + z) ** 2, axis=0) + release
        )
        np.testing.assert_allclose(a[1], [4, 0])
        np.testing.assert_allclose(a[2], [5, 1])
        np.testing.assert_allclose(a[3], release)

    def test_closed_account(self):
        d = s.snap.read(s.ROOT / "sectors.json")
        self.assertEqual(len(d["tests"]), 5)
        for t in d["tests"].values():
            self.assertEqual(len(t), 3)
            for x in t.values():
                self.assertLess(x["error"], 1.0e-9)
                self.assertAlmostEqual(
                    x["difference"], sum(x["spin"]) + x["tail"], places=10
                )
                self.assertAlmostEqual(
                    x["difference"], sum(x["wave"]) + x["tail"], places=10
                )
                self.assertEqual(len(x["wave"]), 113)
                self.assertEqual(np.argmax(np.abs(x["wave"])), 6)
                np.testing.assert_allclose(
                    x["after_match"], x["difference"] - np.array(x["wave"])
                )
                self.assertAlmostEqual(
                    x["difference"], sum(x["components"]) + x["tail"], places=10
                )

            x = t["p2"]
            self.assertGreater(x["components"][0] / x["difference"], 0.86)
            self.assertGreater(sum(x["wave"][4:10]) / x["difference"], 0.70)
            self.assertAlmostEqual(
                x["after_match_4_to_9"],
                x["difference"] - sum(x["wave"][4:10]),
                places=10,
            )
