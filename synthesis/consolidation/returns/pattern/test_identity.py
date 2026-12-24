"""Prediction and control tests for equal initial charges and receiver slopes."""
import unittest
import numpy as np
from . import identity as i


class Matching(unittest.TestCase):
    def test_equal_bills(self):
        for name in i.SHAPES:
            x = i.m.grid(16,54)
            law,prep = name.split("/")
            z,k = i.prepare(x,16,prep)
            r = i.m.observe(x,z,0.)
            self.assertAlmostEqual(r["Q"],i.Q,places=10)
            self.assertAlmostEqual(r["P"],0.,places=10)
            self.assertAlmostEqual(r["current"],0.,places=10)
            if prep.startswith("equal"):
                self.assertAlmostEqual(r["E"],i.energy(1.4,0.),places=8)
                self.assertLessEqual(k,0.)
            else:
                self.assertEqual(k,0.)
                self.assertGreater(r["E"],i.energy(1.4,0.)+.1)

    def test_transfer(self):
        row = i.run("0/equal1.4","0","16")
        self.assertAlmostEqual(row["first"]["core"]["inside"],2.4*.8920972613897051,places=7)
        self.assertLess(abs(row["first"]["local"]["rate"]-.86187),.001)
        self.assertIsNotNone(row["late"]["far"])
        self.assertLess(abs(row["late"]["far"]["velocity"]),1.e-7)
        self.assertLess(row["norm_error"],1.e-8)
        self.assertLess(abs(row["energy_change"]),.002)
        self.assertEqual(row["emitted"],0.)

    def test_exchange(self):
        row = i.run("0/equal2.8","0.001","16")
        self.assertGreater(row["emitted"],1.e-6)
        self.assertLess(row["norm_error"],1.e-8)
        self.assertLess(abs(row["energy_change"]),.002)
        self.assertLess(abs(row["momentum_change"]),.0001)
        self.assertLess(row["edge"],1.e-8)
