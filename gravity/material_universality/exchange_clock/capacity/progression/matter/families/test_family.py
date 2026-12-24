"""Numerical identities for signed alternatives to the product clock."""
import math
import unittest
import numpy as np


class Family(unittest.TestCase):
    def test_control_laws(self):
        from . import law as m
        from .. import action
        for name in action.LAWS:
            for u,s in ((0.,.04),(.2,.07),(.13,.01),(.85,.002)):
                np.testing.assert_allclose(m.flow(name,u,s),action.flow(name,u,s),
                                           atol=2.e-14,rtol=3.e-14)
                self.assertAlmostEqual(m.rate(name,.7,s),action.rate(name,.7,s))

    def test_action_and_momentum_derivatives(self):
        from . import law as m
        u=.15
        f=(1-u/2)/(1+u/2)
        h=(1+u/2)**2
        x=np.array([.6,.8])
        for law in m.ALL:
            for speed in (.008,.48):
                v=np.array([.8,.6])*speed*f/h
                def derivative(x,v,wrt_v):
                    def cost(x,v):
                        z=u/np.sqrt(x@x)
                        lapse=(1-z/2)/(1+z/2)
                        return -m.rate(law,lapse,(v@v)*((1+z/2)**2/lapse)**2)
                    eps=1.e-24
                    return np.array([cost(x,v+i).imag/eps if wrt_v else
                        cost(x+i,v).imag/eps for i in np.eye(2)*1j*eps])
                F,G,M,E=m.flow(law,u,v@v)
                acc=u*(-F*x+G*(x@v)*v)
                np.testing.assert_allclose(derivative(x,v,True),M*v,atol=2.e-13,rtol=3.e-12,err_msg=law)
                def p(t):
                    return derivative(x+t*v,v+t*acc,True)
                dt=2.e-5
                dp=(p(-2*dt)-8*p(-dt)+8*p(dt)-p(2*dt))/(12*dt)
                np.testing.assert_allclose(dp,derivative(x,v,False),atol=5.e-10,err_msg=law)

    def test_local_kinetic_and_nesting_controls(self):
        from . import law as m
        for name in m.ALL:
            u=.18
            f=(1-u/2)/(1+u/2)
            M=m.flow(name,u,0.)[2]
            self.assertAlmostEqual(M*f/(1+u/2)**4,f if name=="add" else 1.)
            self.assertAlmostEqual(m.rate(name,1.,.25),math.sqrt(.75))
            self.assertAlmostEqual(m.rate(name,f,0.),f)
            defect=m.relay(name,.7,.8,.42)
            if name in ("gr","power","negative-power"):
                self.assertLess(abs(defect),1.e-14)
            else:
                self.assertGreater(abs(defect),1.e-8)
        with self.assertRaises(ValueError):
            m.flow("unknown",.1,.01)

    def test_return_is_causal_and_converges_only_for_stable_gain(self):
        from . import law as m
        for kind in m.LOOPS:
            for sign in ("","negative-"):
                name=sign+kind
                v=m.loop(name,.7,.41,256)
                self.assertLess(v["radius"],1.)
                self.assertEqual(v["ticks"][:2],[1.,1.])
                self.assertAlmostEqual(v["ticks"][-1],1/m.denominator(name,.7,.41)[0])
        self.assertGreater(m.loop("ring",.1,.9,24)["radius"],1.)
        self.assertLess(m.loop("negative-smooth",.7,.41,24)["ticks"][2],1.)
