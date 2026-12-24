"""Observables and adverse controls before scoring any alternate time law."""
import math
import unittest
from . import standards as s


class Rates(unittest.TestCase):
    def test_line_and_pulse(self):
        # Emission at A=1/2, observation now. Test the direction of the shift.
        self.assertEqual(s.stretch(.5,0,1),2.)
        self.assertEqual(s.stretch(.5,1,0),.5)
        self.assertEqual(s.stretch(.5,1,1),1.)
        self.assertEqual(s.stretch(.5,1,2),2.)
        self.assertEqual(s.stretch(.5,-1,0),2.)

    def test_light_cone_and_time_label(self):
        for a in (.25,.5,.75,1.):
            for p in (-1.,0.,.03,1.):
                self.assertAlmostEqual(s.stretch(a,p,p+1),1/a)
                self.assertAlmostEqual(s.radial(1/a-1,.31,p,-p),s.radial(1/a-1,.31,0.,0.))
                self.assertAlmostEqual(s.radial(1/a-1,.31,p,0.),
                                       s.radial(1/a-1,.31,0.,0.)*a**(-p))

    def test_known_paths(self):
        # No matter and constant H in the specified time.
        for z in (.1,1.,2.33):
            self.assertAlmostEqual(s.transverse(z,0.,1.,0.,1024),z+z*z/2)
            self.assertAlmostEqual(s.transverse(z,0.,-1.,0.,16384),math.log1p(z),delta=1.e-8)
            self.assertAlmostEqual(s.transverse(z,0.,1.,-1.,1024),z)
        self.assertAlmostEqual(s.future(1.,2.),math.log(2.))
        self.assertAlmostEqual(s.future(0.,2.),.5)
        self.assertEqual(s.remaining(0.),1.)
        self.assertTrue(math.isinf(s.remaining(1.)))

    def test_archived_scores_and_signs(self):
        for name,value in (("microwave",20.5647),("local",58.4071),("giant",15.39)):
            z = s.score(name,0.,0.)
            self.assertAlmostEqual(z["chi2"],value,delta=.006)
            self.assertEqual(z["pass"],name!="local")
            self.assertEqual(len(z["residual"]),13)
            for power in (-1.,.1,1.):
                self.assertEqual(s.score(name,power,-power)["predicted"],z["predicted"])
        self.assertTrue(all(x<0 for x in s.score("local",0.,0.)["residual"]))
