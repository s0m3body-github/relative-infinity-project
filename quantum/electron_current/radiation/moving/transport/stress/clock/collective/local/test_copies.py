"""Independently count final occupations for distinguishable bosonic species."""
from collections import defaultdict
from math import cos, sin, sqrt, pi
import unittest
import numpy as np
from . import copies as c


def occupation(a, b, angles, phase):
    # Unfold the two signs of relative momentum and create four bosons.
    d = a.shape[1]
    states = defaultdict(complex)
    def wave(x):
        return [(2*p+t, 2*(j*d+p)+t, x[j, p]/sqrt(2))
                for j in range(2) for p in range(d) for t in (0, 1)]
    for i, j, x in wave(a):
        for k, l, y in wave(b):
            terms = [((), x*y*phase**(j >= 2*d))]
            for species, index, port in ((0, i, 0), (1, j, 0), (0, k, 1), (1, l, 1)):
                angle = angles[species]
                mix = (-sin(angle), cos(angle)) if port else (cos(angle), sin(angle))
                new = []
                for occ, v in terms:
                    for m, z in enumerate(mix):
                        mode = (species, index, m)
                        new.append((occ+(mode,), z*v*sqrt(1+occ.count(mode))))
                terms = new
            for occ, amp in terms:
                states[tuple(sorted(occ))] += amp
    return sum(abs(x)**2 for occ, x in states.items() if sum(z[2] for z in occ) % 2 == 0)


class Copies(unittest.TestCase):
    def test_creators(self):
        a, b = [v/np.linalg.norm(v) for v in
                (np.array([[.2j, .7], [.3, -.3j]]), np.array([[.5, .4j], [.1j, .9]]))]
        for angles in ((pi/4, pi/4), (.6, .3), (0., pi/4), (pi/4, 0.), (0., 0.)):
            vals = c.ports(a, b, angles)
            for k, val in enumerate(vals):
                self.assertAlmostEqual(val, occupation(a, b, angles, 1j**k), places=12)
        with self.assertRaises(ValueError):
            c.phase([c.ports(a, b, (pi/4, 0.)), [0.]*4])

    def test_dark_and_bright(self):
        pair = c.f.system("local", 2, "medium")
        grid = c.f.internal.grid("medium")[0]
        record = c.read(pair, grid, c.control(pair, "sudden"))
        self.assertAlmostEqual(record["joint"][0], 1., places=6)
        self.assertGreater(record["dark"]["2"]["excitation"], 0.)
        gain = c.read(pair, grid, c.control(pair, "multiplier"))
        self.assertEqual(gain["dark"]["2"]["excitation"], 0.)
        self.assertAlmostEqual(gain["joint"][0], 1., places=6)
        self.assertLess(gain["derivative_error"], 1e-6)
        states = c.control(pair, "frozen")
        equal = c.read(pair, grid, states, states)
        self.assertLess(max(abs(v) for v in equal["joint"]), 1e-8)
        self.assertEqual(equal["dark"]["111"]["total"], 0.)
