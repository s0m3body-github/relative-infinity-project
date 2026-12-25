"""Tests specified by the two-clock protocol before implementing the exchange."""
from dataclasses import astuple
from math import hypot, sqrt
from unittest import TestCase

from . import relational as r


class Exchange(TestCase):
    def test_absorption_sets_mass_and_reemission_sets_recoil(self):
        for p in (-1., 0., 1.):
            for n in (-1, 1):
                k = r.resonance(3., p, n, .7)
                hit = r.absorb(3., p, n, k)
                self.assertAlmostEqual(hit.mass2, 9. + 2*3*.7)
                self.assertAlmostEqual(hit.energy, hypot(3., p) + k)
                self.assertAlmostEqual(hit.momentum, p+n*k)
                self.assertAlmostEqual(hit.emit(n), k)
                out = hit.emit(-n)
                self.assertAlmostEqual(hypot(3., hit.momentum+n*out)+out, hit.energy)

    def test_both_intervals_and_free_mirror_control(self):
        for mass in (1., 3.):
            for k in (1.e-6, .01):
                hits = r.history(k, mass, 0., "coordinate")
                self.assertEqual([z.side for z in hits], [1, 0]*8)
                first, second = r.intervals(hits, r.LEFT)[:2]
                self.assertAlmostEqual(first, 2.)
                a = 1 + 2*k/mass
                self.assertAlmostEqual(second/first, a*(a+2*k), places=11)
                self.assertGreater(second, first)
                self.assertLess(max(h.defect for h in hits), 1.e-12)
                self.assertGreater(hits[0].p_right, 0.)
                self.assertLess(hits[1].p_left, 0.)

    def test_complete_relabel_and_choice_of_observation(self):
        h = r.history(.01, 3., -.8, "coordinate")
        for clock in ("left", "right", "nonlinear"):
            for actual, ref in zip(r.history(.01, 3., -.8, clock), h, strict=True):
                for x, y in zip(astuple(actual), astuple(ref), strict=True):
                    self.assertAlmostEqual(x, y, delta=1.e-9*max(1., abs(y)))
        self.assertEqual(h[:4], r.history(.01, 3., -.8, "coordinate", turns=2))
        self.assertGreater(h[1].left, 1.)
        self.assertNotEqual(r.intervals(h, r.LEFT), r.intervals(h, 5.))

    def test_boost_requires_a_transformed_slice(self):
        for b in (-.8, .338):
            for h, z in zip(r.history(.001, 3., b, "right"),
                            r.history(.001, 3., 0., "coordinate"), strict=True):
                self.assertAlmostEqual((h.time-b*h.position)/sqrt(1-b*b), z.time)
                self.assertAlmostEqual((h.position-b*h.time)/sqrt(1-b*b), z.position)
                self.assertAlmostEqual(h.left if h.side==0 else h.right,
                                       z.left if z.side==0 else z.right)

    def test_stationary_and_circular_checks(self):
        out = r.orbital_echo(24., 512)
        self.assertLess(out["flight_error"], 1.e-8)
        self.assertLess(out["orbit_error"], 1.e-8)
        self.assertLess(out["force_error"], 1.e-8)
        self.assertGreater(out["support_cycles"], 0.)
        self.assertGreater(out["receiver_cycles"], 0.)

    def test_invalid_inputs(self):
        for args in [(0, 1, 0, "left"), (1, -1, 0, "right"),
                     (1, 1, 1, "left"), (1, 1, 0, "wrapped")]:
            self.assertRaises(ValueError, r.history, *args)
        self.assertRaises(ValueError, r.resonance, 1, 1, 0, 1)
        self.assertRaises(ValueError, r.orbital_echo, 12, 31)
