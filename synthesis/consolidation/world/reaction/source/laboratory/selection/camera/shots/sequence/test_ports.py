"""Cross-port prediction must be blind to the receiving red trace."""
import unittest
import numpy as np
from scipy.stats import f
from . import ports as p


class Transfer(unittest.TestCase):
    def test_blind(self):
        for label,j in (("upper",1),("lower",0)):
            traces = p.data()
            a = p.fit(traces,"nominal35",label,"all")
            traces[j][1] += 10.
            b = p.fit(traces,"nominal35",label,"all")
            self.assertEqual(a["model"],b["model"])
            np.testing.assert_array_equal(a["test"]["opposite"]["predicted"],
                                          b["test"]["opposite"]["predicted"])
            self.assertNotEqual(a["test"]["opposite"]["rms"],b["test"]["opposite"]["rms"])

    def test_constant_signal(self):
        for width in (.3,.6):
            self.assertAlmostEqual(p.integral(width,1.e20,.5,1.,.04,64),.5)
            self.assertAlmostEqual(p.integral(width,1.5,.4,None,0.,64),
                                   .4*np.exp(-.5*(2*np.pi*width/1.5)**2))

    def test_limit_no_signal(self):
        self.assertAlmostEqual(p.extreme(0.),f.sf((p.RED/p.GREY)**2,19,19))
        self.assertAlmostEqual(p.extreme(p.required(.05)),.05,places=10)
        self.assertEqual(p.extreme(.8),1.)

    def test_physical_integration(self):
        for case in ("nominal35","low0","full35","pulse0"):
            shape = p.carrier(case,.56)
            c = p.integral(*shape,None,0.,128)
            ref = p.PULSE["contrast"] if case.startswith("full") else p.im.C
            velocity = p.im.SIGMA["pulse" if case.startswith("full") else case.rstrip("035")]
            self.assertAlmostEqual(c,ref*np.exp(-.5*(velocity*p.im.slope(-50.,-3.5 if case.endswith("35") else 0.))**2))

    def test_gain_extrema(self):
        for gain in (.8,1.,1.4):
            for c in (.01,.4,.9):
                x = np.array([.5-.5*c,.5+.5*c])
                self.assertAlmostEqual(np.ptp(x*gain/(1+(gain-1)*x)),p.span(c,gain))
        self.assertAlmostEqual(p.RED,.1759227,places=6)
