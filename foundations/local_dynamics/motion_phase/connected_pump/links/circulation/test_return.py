"""A local delay must account for the observer independently of its conserved current."""
import unittest
import numpy as np


class Return(unittest.TestCase):
    def test_isolated_period_and_free_mass(self):
        from . import returns as r
        for period in (3,4,6):
            w,c,s=r.coefficients(period)
            last,now=.3,.7
            for _ in range(period):
                last,now=now,2*c*now-last
            np.testing.assert_allclose([last,now],[.3,.7],atol=2e-15)
            epsilon=1.e-6
            self.assertAlmostEqual((np.arccos(c-s*epsilon)-w)/epsilon,1.,delta=1.e-6)
        with self.assertRaises(ValueError):
            r.coefficients(2)

    def test_launch_derivative(self):
        from . import returns as r
        k=np.array([.15,1.3,-1.7])
        for period in (3,4,6):
            def start(nodes):
                return r.prepare("forward",10,nodes,.002,period,0.)
            for z,lo,hi in zip(start(k),start(k-.00001),start(k+.00001)):
                np.testing.assert_allclose(z[:,1],(hi[:,0]-lo[:,0])/.00002,
                                           atol=2.e-8,rtol=1.e-7)

    def test_signed_current_and_image(self):
        from . import returns as r
        for period in (3,4,6):
            def simulate(tag):
                q=r.block(tag,.75,2,r.grid.nodes(12),10,.35,period,0.)
                self.assertLess(q["flux_error"],1.e-9)
                self.assertLess(q["conservation"],1.e-9)
                self.assertTrue(np.all(q["signal"]>=1.-1.e-10))
                return r.observe(q)
            a,b,z=map(simulate,("forward","backward","fixed"))
            for key in ("position","image"):
                np.testing.assert_allclose(a[key],-np.array(b[key]),atol=1.e-9)
                np.testing.assert_allclose(z[key],0.,atol=1.e-9)
                self.assertGreater(a[key][0],.1)
        with self.assertRaises(ValueError):
            r.block("fixed",1.,2,r.grid.nodes(4),10,.99,3,0.)

    def test_dispersion_limit_and_nonpositive_local_counterexample(self):
        from . import returns as r
        from ... import pump
        q=r.block("forward",.75,2,r.grid.nodes(8),10,.025,4,0.)
        ref=pump.propagate("forward",10,8,1024,.75,2)
        np.testing.assert_allclose(q["position"].mean(0),ref["position"],atol=.002)
        # One unit of total signed action can have a negative local share.
        a=np.array([2.,0.])
        b=np.array([0.,np.sqrt(3.)])
        self.assertAlmostEqual((a*a-b*b).sum(),1.)
        self.assertLess((a*a-b*b)[1],0.)

    def test_positive_moment_is_averaged_before_division(self):
        from . import returns as r
        m=np.array([[2.,2.],[0.,0.]])
        s=np.array([[1.,1.],[3.,3.]])
        y=r.observe(dict(moment=m,signal=s,initial_signal=s,initial_moment=0*m,position=m))
        np.testing.assert_allclose(y["image"],.5)
