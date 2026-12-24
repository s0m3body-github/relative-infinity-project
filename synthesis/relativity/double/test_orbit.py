"""Falsification and calibration tests for the Double Pulsar study."""

import math
import unittest
from . import orbit as o


class DoublePulsar(unittest.TestCase):
    def test_separation_only(self):
        x = o.eclipse_geometry()
        self.assertAlmostEqual(x["angle_product"], 0.5013216, places=7)
        self.assertLess(x["same_weights"], x["kramer_min"])
        self.assertGreater(x["free_weights"], x["kramer_min"])
        self.assertLess(x["free_weights"], x["hu_min"])
        self.assertGreater(x["needed_radius_ratio"], 1.04)

    def test_transfer(self):
        bound = o.spin_bounds()
        lo, hi = bound["precession"]
        self.assertTrue(lo < 5.074005 < hi)
        self.assertLess(hi, o.bounds("spin_iterative")[0])
        self.assertGreater(lo, o.bounds("spin")[0])
        self.assertLess(hi, o.bounds("spin")[1])
        self.assertGreater(bound["min_iterative_current"], bound["current"][1])
        q = o.solve(1.28)
        a = o.solve(1.28, current=0)
        b = o.solve(1.28, transport=0)
        for key in ["spin", "drag"]:
            self.assertAlmostEqual((a[key] + b[key]) / q[key], 1, delta=0.0001)
        self.assertLess(max(a["spin"], b["spin"]), o.bounds("spin")[0])
        self.assertAlmostEqual(o.ALL_GEOMETRY[0], 0.01)
        self.assertAlmostEqual(o.ALL_GEOMETRY[1], 2.9)
        self.assertLess(bound["beta"][0], q["beta"])
        self.assertGreater(bound["beta"][1], q["beta"])

    def test_controls(self):
        self.assertAlmostEqual(o.MERGED[0], 0.55)
        self.assertAlmostEqual(o.MERGED[1], 2.90)
        self.assertGreater(o.RICKETT[0], o.KRAMER[1])
        self.assertAlmostEqual(o.distance(1.9, o.MERGED), 0)
        self.assertAlmostEqual(o.distance(0.81, o.MERGED), 0)
        self.assertGreater(o.distance(0.90, o.KRAMER), 0)
        self.assertAlmostEqual(o.tilt(9.65), 0.6504, delta=0.003)
        self.assertNotIn("decay_h", o.DATA)
        self.assertNotIn("gamma_h", o.DATA)
        self.assertLess(o.COMMON_X[0], o.COMMON_X[1])

    def test_external_calibration(self):
        q = o.solve(1.28)
        self.assertAlmostEqual(q["mass_a"], 1.338185, delta=0.000005)
        self.assertAlmostEqual(q["mass_b"], 1.248868, delta=0.000005)
        self.assertAlmostEqual(q["second"], 0.000439, delta=0.000001)
        self.assertAlmostEqual(q["drag"], -0.000483, delta=0.000002)
        self.assertAlmostEqual(q["advance"], 16.899323, delta=1e-11)
        self.assertAlmostEqual(q["x"], 1.415028603, delta=1e-13)
        self.assertAlmostEqual(q["quadrupole"], -1.247810, delta=0.000003)
        self.assertAlmostEqual(q["gamma"], 383.997, delta=0.002)
        self.assertAlmostEqual(q["spin"], 5.074005, delta=0.000016)
        self.assertAlmostEqual(q["range"], 6.151, delta=0.002)
        self.assertAlmostEqual(
            q["decay"], q["quadrupole"] - 0.0000175 + 0.000023 * 1.28
        )
        self.assertAlmostEqual(q["gamma"], q["motion"] + q["potential"])
        self.assertLess(abs(o.signed(q)["decay"]), 1)
        self.assertGreater(abs(o.signed(q)["spin_iterative"]), 2)
        self.assertLess(abs(o.signed(q)["spin"]), 1)

    def test_reciprocity(self):
        q = o.solve(1.28)
        xa = q["mass_a"] / (q["mass_a"] + q["mass_b"])
        chi = (
            o.C
            * 2
            * math.pi
            * o.NU
            * 1.28e38
            / (o.G * (q["mass_a"] * o.SUN * o.C**3 / o.G) ** 2)
        )
        expected = (
            -3
            * q["beta"] ** 3
            * chi
            * xa
            * (1 + xa / 3)
            / (1 - o.E**2) ** 1.5
            * o.N
            * o.YEAR_DEG
        )
        self.assertAlmostEqual(q["drag"], expected, delta=1e-15)
        self.assertAlmostEqual(o.solve(0.0)["drag"], 0.0)
        self.assertAlmostEqual(o.solve(0.0)["spin_loss"], 0.0)
        self.assertAlmostEqual(o.solve(1.28, spin=0.0)["spin"], 0.0)
        self.assertAlmostEqual(o.solve(1.28, spin=0.0)["drag"], 0.0)
        self.assertGreater(o.solve(1.28, spin=0.0)["decay"], q["decay"])
        self.assertLess(o.solve(1.28, second=0.0)["decay"], q["decay"])

    def test_joint(self):
        q = o.solve(1.28, **o.controls("common"))
        z = o.signed(q)
        self.assertLess(max(abs(z[k]) for k in o.MAIN), 2.0)
        self.assertGreater(abs(z["scintillation"]), 2.0)
        self.assertLess(o.distance(q["tilt"], o.MERGED), 1e-10)
        self.assertGreater(abs(o.signed(o.solve(1.28))["x_h"]), 3.0)
        self.assertGreater(abs(o.signed(o.solve(1.28, angle=1.9))["gamma"]), 2.0)
        self.assertGreater(abs(o.signed(o.solve(1.28, angle=0.9))["zs"]), 2.0)
        for k in ("motion", "potential"):
            self.assertGreater(abs(q[k] - 384.045) / 0.094, 1000)
