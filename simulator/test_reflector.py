"""Frozen controls for storage, the erased direction and the oscillator field."""
from math import sqrt
import unittest

from . import reflector as r
from .relational import absorb, history


class Storage(unittest.TestCase):
    def test_equal_scalar_data(self):
        for m in (1., 3.):
            for q in (1.e-6, .01):
                pair = [absorb(m, -s*q, s, q) for s in (1, -1)]
                self.assertEqual(*pair)
                self.assertAlmostEqual(pair[0].emit(-1), q)
                self.assertAlmostEqual(pair[1].emit(1), q)

    def test_known_delay_not_bare_wait(self):
        for b in (-.8, 0., .338):
            for tau in (.01, .1, .5, 1.):
                hits = r.stored(.01, 1., b, tau)
                self.assertAlmostEqual(hits[1]["elapsed"], 2+tau*sqrt(1.02))
                self.assertGreater(hits[1]["elapsed"], 2+tau)
                self.assertLess(max(z["balance"] for z in hits), 1.e-11)
                if b == 0:
                    self.assertAlmostEqual(hits[0]["out"], .01/1.02)

    def test_instantaneous_regression(self):
        for z, h in zip(r.stored(.001, 3., .8, 0.)[:16], history(.001, 3., .8, "left"), strict=True):
            self.assertAlmostEqual(z["arrival"], h.time)
            self.assertAlmostEqual(z["out"], h.outgoing)
            self.assertAlmostEqual(z["incident"], h.excess/(2*(3 if h.side else 1)))

    def test_invalid_storage(self):
        self.assertRaises(ValueError, r.stored, .01, 1., 0., -.1)


class Field(unittest.TestCase):
    def test_two_distinct_couplings(self):
        for direct in (True, False):
            self.assertEqual(r.reflectivity(1., 1., direct), 1.)
            self.assertEqual(r.reflectivity(1., 0., direct), 0.)
        self.assertLess(r.reflectivity(.01, 1., False), .001)
        self.assertGreater(r.reflectivity(.01, 1., True), .999)

    def test_dark_and_zero_coupling(self):
        for free in (False, True):
            rates = r.local(1+2j, -1-2j, 0j, 0j, 1., free)
            self.assertEqual(rates, (0j, 0j, 0., 0.))
        self.assertEqual(r.local(1+2j, 0j, 0j, 0j, 0., True), (0j, 0j, 0., 0.))

    def test_local_flux_accounts_for_both_exchanges(self):
        a,b,q,v = 1+2j, -.3j, .7j, -.5+.2j
        dv,c,acc,force = r.local(a,b,q,v,1.3,True)
        change = (v.conjugate()*(q+dv)).real
        self.assertAlmostEqual(change, abs(a)**2+abs(b)**2-abs(a+c)**2-abs(b+c)**2)
        self.assertAlmostEqual(force, abs(a)**2-abs(b)**2-abs(a+c)**2+abs(b+c)**2)
        self.assertAlmostEqual(acc*(1+(abs(q)**2+abs(v)**2)/2),force)
