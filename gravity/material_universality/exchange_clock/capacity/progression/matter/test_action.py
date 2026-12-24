"""Tests of a single material rate for local ticks and orbital acceleration."""
import unittest
import numpy as np


class MaterialAction(unittest.TestCase):
    def test_rates_and_local_inertia(self):
        from . import action as a
        from .. import star
        for u in (0., .012, .35):
            f,h,*_ = star.d.local("alternating",u)
            for name in a.LAWS:
                for q in (0.,1e-8,.32,.82):
                    r = a.rate(name,f,q)
                    if name != "smooth":
                        self.assertAlmostEqual(r,star.clock(name,f,q))
                    if not u:
                        self.assertAlmostEqual(r,np.sqrt(1-q))
                mass = a.flow(name,u,0.)[2]*f/h**2
                self.assertAlmostEqual(mass, f if name=="add" else 1.)
                self.assertAlmostEqual(a.rate(name,f,0.),f)

    def test_euler_lagrange_by_independent_differentiation(self):
        from . import action as a
        for u in (.0004,.16,.41):
            f=(1-u/2)/(1+u/2)
            h=(1+u/2)**2
            x=np.array([.6,.8])
            for speed in (0.,.04,.62):
                v=np.array([.8,.6])*speed*f/h
                for name in a.LAWS:
                    # Differentiate the original action, without the analytic coefficients.
                    def lagrangian(x,v):
                        z=u/np.sqrt(x@x)
                        lapse=(1-z/2)/(1+z/2)
                        length=(1+z/2)**2
                        return -a.rate(name,lapse,(v@v)*(length/lapse)**2)
                    def derivative(x,v,wrt_v):
                        eps=1.e-24
                        return np.array([lagrangian(x,v+i).imag/eps if wrt_v else
                            lagrangian(x+i,v).imag/eps for i in np.eye(2)*1j*eps])
                    F,G,M,E=a.flow(name,u,v@v)
                    acc=u*(-F*x+G*(x@v)*v)
                    np.testing.assert_allclose(derivative(x,v,True),M*v,atol=2e-13)
                    self.assertAlmostEqual(E,M*(v@v)-lagrangian(x,v))
                    def p(t):
                        return derivative(x+t*v,v+t*acc,True)
                    dt=5.e-5
                    dp=(p(-2*dt)-8*p(-dt)+8*p(dt)-p(2*dt))/(12*dt)
                    np.testing.assert_allclose(dp,derivative(x,v,False),atol=3e-10)

    def test_product_and_weak_solar_perturbation(self):
        from . import action as a
        from ..star import d
        for u,s in ((.05,.17),(.001,.002),(2.e-8,3.e-8)):
            f,h,A,B=d.local("alternating",u)
            F,G,*_=a.flow("gr",u,s)
            self.assertAlmostEqual(F,A*(f/h)**2+B*s)
            self.assertAlmostEqual(G,2*(A+B))
        x=np.array([1.,0.,0.])
        v=np.sqrt(u)*np.array([.4,.85,-.13])
        def acceleration(name):
            F,G,*_=a.flow(name,u,v@v)
            return u*(-F*x+G*(x@v)*v)
        shift=a.first_order(x,v,u,1.)
        np.testing.assert_allclose(acceleration("add")-acceleration("gr"),
                                   shift,rtol=1.e-6,atol=1.e-22)
        self.assertLess(np.linalg.norm(acceleration("smooth")-acceleration("gr")),1e-21)

    def test_wrong_domains(self):
        from . import action as a
        for name,u,s in (("bad",.1,.1),("gr",2.,0.),("add",.3,.99),
                         ("smooth",-.01,0.),("add",.2,-.01)):
            with self.assertRaises(ValueError):
                a.flow(name,u,s)
