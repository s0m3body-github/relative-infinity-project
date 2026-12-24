"""Preregistered identities and failure cases for the support experiment."""
from fractions import Fraction as F
import math
import unittest

from . import laws, layers, stars


class LoadTests(unittest.TestCase):
    def test_single_pair_not_constant(self):
        for u in (0., 0.125, 0.33, 1.):
            f,h,a,b = laws.field("once1",u)
            self.assertAlmostEqual(f,(2-u)/(2+u))
            self.assertAlmostEqual(h,(1+u/2)**2)
            self.assertAlmostEqual(f*h,1-u*u/4)
            self.assertAlmostEqual(a,1/(1-u*u/4))
            self.assertAlmostEqual(b,1/(1+u/2))
        self.assertNotEqual(laws.field("fixed1",.5)[1],laws.field("once1",.5)[1])

    def test_material_minimum(self):
        for name in laws.NAMES:
            for u in (.01,.35,.9):
                f,h,a,b = laws.field(name,u)
                t = laws.tension(name,u)
                speed = f/h
                self.assertTrue(0 < speed <= f <= 1)
                self.assertAlmostEqual(t*speed,f*f)
                for scale in (.7,1.,1.4):
                    length = scale/h
                    self.assertAlmostEqual(t*length+speed/length-2*f,
                                           t*(length-1/h)**2/length)
                for index,derivative in enumerate((-a,b)):
                    def log(v):
                        return math.log(laws.field(name,v)[index])
                    self.assertAlmostEqual(derivative,(log(u+1e-5)-log(u-1e-5))/2e-5,8)

    def test_rays(self):
        for name,expected in [("once1",3*math.sqrt(3)),("fixed1",(11+5*math.sqrt(5))/4),
                              ("limit",2*math.e)]:
            self.assertAlmostEqual(laws.critical(name)[1],expected,11)
        for name in laws.NAMES:
            self.assertLess(laws.direct_error(name),2e-12)

    def test_single_shell(self):
        for name in laws.NAMES:
            result = layers.exact(name,[2],[F(1,5)],"volume")
            defect = result["work"]/result["charge"]-1
            if name.startswith("once") or name=="limit":
                self.assertEqual(defect,0)
            elif name.startswith("every"):
                self.assertGreater(defect,0)
            else:
                self.assertLess(defect,0)

    def test_two_shells(self):
        m,n = F(1,50), F(3,50)
        a,b = 1,3
        for support in ("volume","surface"):
            d = -m*n/(2*b)
            if support=="volume":
                d += F(a,b)**3*(2*m*n+n*n)/(2*b)
            for k in (1,2,4,8):
                out = layers.exact(f"once{k}",[a,b],[m,n],support)
                self.assertEqual(out["work"]-m-n,d*m*(F(1,a)-F(1,b))/(2*k*k))
                self.assertLess(out["work"],m+n)

    def test_uniform_profile(self):
        for kind,sign in (("volume",1),("surface",-1)):
            for name in ("once1","once2","fixed1","every4","limit"):
                r = layers.profile(name,kind,3,4096,.10)
                self.assertLess(abs(r["work_ratio"]-r["continuum"]),2e-5)
                if name=="once1":
                    self.assertAlmostEqual(r["continuum"],1+sign*3/140*.1**2,12)
                    self.assertGreater(sign*(r["work_ratio"]-1),0)

    def test_two_coordinates(self):
        for name in ("once1","every4","fixed1","limit"):
            for gamma in (1.5,2.0):
                r,z = [stars.solve(name,gamma,.08,method) for method in ("radius","enthalpy")]
                for x in (r,z):
                    self.assertLess(abs(x["virial_error"]),2e-7)
                    self.assertLess(abs(x["moment_error"]),2e-7)
                    self.assertLess(abs(x["boundary_error"]),2e-9)
                    self.assertGreater(x["surface"],0)
                    self.assertLess(x["surface"],x["center"])
                self.assertLess(abs(r["surface"]-z["surface"]),2e-7)
                self.assertLess(abs(r["excess_ppm"]-z["excess_ppm"]),.02)
                if name=="limit":
                    self.assertLess(abs(r["excess_ppm"]),.02)
                if name=="fixed1":
                    self.assertGreater(r["excess_ppm"],0)

    def test_invalid_load_or_profile(self):
        for name in laws.NAMES:
            with self.assertRaises(ValueError):
                laws.field(name,2.)
        with self.assertRaises(ValueError):
            layers.exact("once1",[1,1],[F(1,10)]*2,"volume")
        with self.assertRaises(ValueError):
            layers.exact("fixed1",[1,2],[F(-1,20),F(1,10)],"surface")


if __name__=="__main__":
    unittest.main()
