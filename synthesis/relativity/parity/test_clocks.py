import unittest
from . import clocks as c


class Clocks(unittest.TestCase):
    def test_exact(self):
        out = c.run("proper", 0, 0)
        self.assertAlmostEqual(out["lithium"]["measured_ppb"], 1.5, delta=0.055)
        self.assertAlmostEqual(out["lithium"]["sigma_ppb"], 2.3, delta=0.06)
        self.assertAlmostEqual(out["lithium"]["beta"], 0.338, delta=0.001)
        self.assertGreater(out["lithium"]["signed_MHz"], -3.0)
        self.assertLess(out["lithium"]["signed_MHz"], 0.0)
        self.assertAlmostEqual(out["lift"]["signed"], -0.50, delta=0.01)
        self.assertAlmostEqual(out["muon"]["signed"], 0.00051)
        self.assertEqual(len(out["motion"]["points"]), 7)
        self.assertEqual(len(out["kaon"]), 3)
        self.assertAlmostEqual(out["kaon"]["combined"]["signed"], -0.036)
        # The plotted 14.8 m/s point straddles the reading precision.
        self.assertEqual(
            [i for i, x in enumerate(out["motion"]["points"]) if not x["supported"]],
            [3],
        )
        self.assertFalse(out["passes"])
        self.assertTrue(c.run("proper", 2, 0)["passes"])

    def test_controls(self):
        self.assertFalse(c.run("absent", 0, 0)["passes"])
        self.assertFalse(c.run("quadratic", 0, 0)["lithium"]["pass"])
        self.assertEqual(c.run("floor", 0, 0)["lithium"]["prediction_ppb"], 0.0)
        self.assertFalse(c.run("floor", 0, 0)["muon"]["pass"])
        self.assertLess(
            c.run("proper", 0, -1)["lithium"]["sigma_ppb"],
            c.run("proper", 0, 1)["lithium"]["sigma_ppb"],
        )

    def test_missing(self):
        with self.assertRaises(ValueError):
            c.join([])
