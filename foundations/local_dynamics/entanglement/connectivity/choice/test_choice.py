"""Keep the planar, isotropic, finite, communication and published controls separate."""
import math
import unittest
import numpy as np


class Choice(unittest.TestCase):
    def test_isotropic_and_planar(self):
        from .kernel import correlation as c
        for n in (2,3,6,11,14,30):
            t=math.pi/(2*n)
            self.assertAlmostEqual(c(t,3,2,0),math.cos(t),places=11)
            for d in (2,3,4,8):
                self.assertAlmostEqual(c(t,d,1,0),1-1/n,places=10)
                self.assertAlmostEqual(c(t,d,3,1),1-1/n,places=10)
            self.assertAlmostEqual(c(t,2,2,0),1-1/n**2,places=11)
            self.assertAlmostEqual(c(math.pi-t,3,2,0),-math.cos(t),places=10)
        self.assertAlmostEqual(c(0.,3,2,0),1.)
        self.assertAlmostEqual(c(math.pi/2,3,2,0),0.)

    def test_rank_is_local_before_exchange(self):
        from .events import evaluate
        a=np.array([[.9,-.3],[-.7,.1],[.55,.55]])
        b=np.array([[-.1,-.8],[.2,.9],[.4,-.8]])
        x=evaluate(a,b,0)
        # Row zero picks opposite candidates. Reversing the selector reverses A.
        self.assertEqual(list(x["send_a"]),[-1.,-1.,1.])
        self.assertEqual(list(x["send_b"]),[1.,1.,-1.])
        self.assertEqual(list(x["independent"]),[-1.,-1.,-1.])
        np.testing.assert_array_equal(x["a_sender"],evaluate(a,-b,0)["a_sender"])
        np.testing.assert_array_equal(x["b_sender"],evaluate(-a,b,0)["b_sender"])
        for key in ("send_a","independent","product","minimum"):
            np.testing.assert_array_equal(x[key],evaluate(-a,-b,0)[key])
        np.testing.assert_array_equal(x["send_a"],evaluate(b,a,0)["send_b"])
        np.testing.assert_array_equal(evaluate(a,b,1)["send_a"],np.sign(a[:,0]*b[:,0]))

    def test_signed_transfers(self):
        from .kernel import run
        from ..transfer import run as controls
        row=run("3","2","0")
        old=controls("2","0")
        self.assertAlmostEqual(row["delft"]["expected"],240.,places=6)
        self.assertEqual(row["delft"]["observed"],237)
        for k,r in row["ions"].items():
            for n,q in r["rows"].items():
                self.assertAlmostEqual(q["signed"],old["ions"][k]["rows"][n]["signed"],places=9)
        self.assertGreater(run("3","2","1")["ions"]["plus"]["required"],1.)

    def test_deterministic_quadrature_checks(self):
        from .kernel import correlation as c
        for d in (2,3,5,16):
            for m in (2,4,8):
                for b in (0,2,16):
                    self.assertLess(abs(c(.381,d,m,b,48)-c(.381,d,m,b,96)),2.e-9)
