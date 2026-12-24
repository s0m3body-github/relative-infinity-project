"""Frozen reference successes for the metastable hydrogenic level."""

import unittest
from math import cos, exp, sin, sqrt

from quantum.electromagnetism.two_photon import magnetic
from gravity.quantum_exchange.hydrogen_source import atom
from simulator.evidence import evaluate


class IonCurrent(unittest.TestCase):
    def test_retarded_current_has_the_one_electron_weak_charge_limit(self):
        lo, hi = magnetic.magnetic_rate(1)
        self.assertAlmostEqual(float((lo + hi) / 2) / 2.496e-6, 1, delta=0.001)
        self.assertAlmostEqual(float(magnetic.magnetic_rate(18)[0]) / 9.08e6, 1, delta=0.002)

    def test_finite_moment_enclosures_nest_and_resolve_rates(self):
        for z in (1, 2, 8, 9, 16, 18, 28, 36):
            with self.subTest(z=z):
                a, b = magnetic.magnetic_rate(z, 4)
                c, d = magnetic.magnetic_rate(z, 9)
                self.assertLessEqual(a, c)
                self.assertLessEqual(d, b)
                self.assertLess(float((d - c) / c), 1e-10)
        for z, terms in ((0, 5), (138, 5), (18, 0)):
            with self.assertRaises(ValueError):
                magnetic.magnetic_rate(z, terms)

    def test_krypton_against_direct_radial_quadrature(self):
        # Normalize the two spinors separately by numerical integration in Compton units.
        s = 36 * float(atom.ALPHA)
        g = sqrt(1 - s*s)
        e = sqrt((1 + g)/2)
        decay = s/(2*e)
        c = -s/(1 + g)
        b = (decay + (1 + e)*c)/(g + s*decay/(1 + e))
        d = -decay*b/(1 + e)
        k = e-g
        step = 60/(s*8192)
        n1 = n2 = cross = 0.0
        for i in range(1, 8193):
            r = i * step
            p1 = r**g * exp(-s*r)
            q1 = c*p1
            base = r**g * exp(-decay*r)
            p2, q2 = base*(1+b*r), base*(c+d*r)
            y = k*r
            j1 = (sin(y)/y - cos(y))/y
            weight = 1 if i == 8192 else 4 if i % 2 else 2
            n1 += weight*(p1*p1 + q1*q1)
            n2 += weight*(p2*p2 + q2*q2)
            cross += weight*j1*(p1*q2 + q1*p2)
        rate = 4*float(atom.ALPHA*atom.ME*atom.C**2/atom.HBAR)*k*cross**2/(n1*n2)
        self.assertAlmostEqual(rate / float(magnetic.magnetic_rate(36)[0]), 1, delta=2e-7)

    def test_same_calibrations_repair_argon_and_keep_the_controls(self):
        old = evaluate(case="hydrogenic-2s-ion-lifetimes")[0]
        new = evaluate(case="hydrogenic-current-ion-lifetimes")[0]
        self.assertEqual((old["status"], new["status"], new["standard"]["status"]), ("GAP", "PASS", "PASS"))
        self.assertEqual(old["criterion"], new["criterion"])
        for p, q in zip(old["comparison"]["points"], new["comparison"]["points"], strict=True):
            for key in ("setting", "observed", "observed_se", "standard", "source", "standard_source"):
                self.assertEqual(p[key], q[key])
        self.assertEqual(evaluate(case="hydrogenic-current-helium-rate")[0]["status"], "PASS")

    def test_charge_transfer_and_measured_single_photon_fraction(self):
        lifetimes = evaluate(case="hydrogenic-current-heavy-lifetimes")[0]
        branch = evaluate(case="krypton-magnetic-branch")[0]
        for report in (lifetimes, branch):
            self.assertEqual((report["status"], report["standard"]["status"]), ("PASS", "PASS"))
        self.assertEqual([p["observed"] for p in lifetimes["comparison"]["points"]], [217.1, 36.8])
        p, = branch["comparison"]["points"]
        self.assertEqual((p["observed"], p["observed_se"]), (0.356, 0.015))
        self.assertGreater(abs(p["observed"]) / p["observed_se"], 23)
