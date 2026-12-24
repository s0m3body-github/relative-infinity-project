"""Check the charge and energy of a scalar pulse before interpreting any transient."""
import unittest
import numpy as np
from . import pairing as p


class Pairing(unittest.TestCase):
    def test_return(self):
        n = 32
        x = p.o.g.m.grid(n,110)
        for s in (-.12,0.,.12):
            q = p.o.g.rest(.25,1.)
            z = p.o.g.wave(x,.25,s,1.)*np.exp(.71j)
            w = p.mix(z,.13+.04j)
            a,b = [p.o.g.account(f,n,1.) for f in (z,w)]
            for key in ("E","P"):
                self.assertAlmostEqual(a[key],b[key],places=9)
            base,r = p.separate(b["Q"],p.charge(w,n))
            self.assertAlmostEqual(base,q["Q"],places=8)
            self.assertLess(float(np.max(abs(p.unmix(w,r)-z))),1.e-8)
            self.assertGreater(b["Q"],base+.03)
            self.assertAlmostEqual(float(np.sqrt(b["E"]**2-b["P"]**2)),q["E"],places=7)

    def test_scalar_update_commutes(self):
        n = 16
        x = p.o.g.m.grid(n,90)
        z = p.o.start(x,n,12,16)
        for law in ("1","linear","0","0.5"):
            a,b = z.copy(),p.mix(z,.11j)
            p.o.advance(a,n,law,12*n,16*n+1)
            p.o.advance(b,n,law,12*n,16*n+1)
            err = float(np.max(abs(b-p.mix(a,.11j))))
            if law in ("1","linear"):
                self.assertLess(err,1.e-11)
            else:
                self.assertGreater(err,.0001)

    def test_signed_packets(self):
        s = p.run("12","16","1","16",times=(80,100))
        self.assertLess(s["samples"][-1]["symmetry"],1.e-9)
        self.assertIsNotNone(s["samples"][0]["right"]["20"])
        self.assertTrue(np.isfinite(s["samples"][1]["right"]["20"]["held_mass_error"]))
