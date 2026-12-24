import unittest
import numpy as np
from . import rubidium as r,boost as b


class ClockLink(unittest.TestCase):
    def test_derivative(self):
        for w in (np.ones(1),b.weights(6,"ramp")):
            k=b.kernel(w)
            a=.21
            p=.0006
            _,v,t=b.band(a,p,w)
            self.assertAlmostEqual(float(2*(1-t)/(v*v)),b.slope(a,k),delta=1.e-5)

    def test_compensating_work(self):
        w=np.ones(1)
        for key in r.WORK:
            v=r.predict(w,0.,key)
            self.assertEqual(v["gps"]["predicted"],0.)
            self.assertEqual(v["isotopes"]["predicted"],0.)
        x=.002
        a=r.predict(w,x,"phase")
        i=r.predict(w,x,"inertia")
        c=r.predict(w,x,"compensated")
        self.assertAlmostEqual(c["gps"]["predicted"],0.,places=10)
        self.assertEqual(i["isotopes"]["predicted"],0.)
        self.assertGreater(c["isotopes"]["predicted"],2*a["isotopes"]["predicted"])
        self.assertAlmostEqual(i["gps"]["predicted"],2*a["gps"]["predicted"],places=10)
        self.assertGreater(a["isotopes"]["predicted"],0.)
        with self.assertRaises(ValueError):r.reduce([])
