import unittest
import numpy as np
from . import j1537 as j


class Transfer(unittest.TestCase):
    def test_frozen_inverse(self):
        x=j.CENTRE[:,None]
        I=lambda m:1.425+0*m
        for model in j.LAWS:
            q=j.orbit(x,I,model,"clock","nominal")
            self.assertAlmostEqual(q["gamma"][0],2070.8,places=7)
            self.assertAlmostEqual(q["mass_a"][0],1.333,delta=.003)
            self.assertAlmostEqual(q["mass_b"][0],1.346,delta=.003)
            self.assertAlmostEqual(q["range"][0],6.63,delta=.02)
            self.assertAlmostEqual(q["spin"][0],.51,delta=.01)
            self.assertAlmostEqual(q["quad"][0],-192.44,delta=.3)
            self.assertAlmostEqual(q["shape"][0],.975,delta=.002)
            x2=x.copy()
            x2[5]=q["shape"]
            r=j.orbit(x2,I,model,"shape","nominal")
            np.testing.assert_allclose(r["gamma"],q["gamma"],atol=1.e-7,rtol=0.)
            # Changing the reserved target cannot alter the orbit.
            x2[4]=10000
            np.testing.assert_array_equal(j.orbit(x2,I,model,"shape","nominal")["gamma"],r["gamma"])
            np.testing.assert_allclose(q["motion"]+q["potential"],q["gamma"])

    def test_correction(self):
        c=j.catalog()
        self.assertLess(np.max(np.abs(np.array(c["prior_differences"])[:,1:])),.0002)
        for v in c["fields"].values():
            self.assertLess(v["refinement"],.002)
            self.assertLess(v["midpoint"],.002)
        a=j.external(np.array([[1.51,-25.31,1/.94]]))
        self.assertAlmostEqual(a["shk"][0],53.3,delta=.6)
        self.assertAlmostEqual(a["PJM17_best"][0]-a["shk"][0],-5.1,delta=.4)
        self.assertGreater(a["historical"][0],a["PJM17_best"][0])
        with self.assertRaises(ValueError):
            j.external(np.array([[1.51,-25.31,0.10]]))
        with self.assertRaises(ValueError):
            j.reduce([])
