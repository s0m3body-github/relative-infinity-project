"""Check flux, nested preparations and symmetry before scoring any observation."""
import unittest
import numpy as np


class Diagonal(unittest.TestCase):
    def test_signed_stencils(self):
        from . import model as m
        # A finite translation generator must differentiate the very same dispersion.
        for radius in (2,4,6):
            c = m.weights(radius)
            j = np.arange(1,radius+1,dtype=float)
            self.assertAlmostEqual(c@(j*j),2.)
            for power in range(2,radius+1):
                self.assertAlmostEqual(c@((j/radius)**(2*power)),0.,places=12)
            E,V = m.free(24,1.3,False,radius)
            def at(k):
                return m.free(24,k,False,radius)[0]
            np.testing.assert_allclose(V,(at(1.30001)-at(1.29999))/2.e-5,atol=2.e-8)
            self.assertGreaterEqual(E.min(),0.)
            self.assertLess(abs(E[1]-m.free(24,1.3,True)[0][1]),.002)

    def test_potential_and_velocity(self):
        from . import model as m
        g = m.setup(14,10,.5,-1.2,"full",30.,30.,False,0.)
        x = np.arange(10)/10
        z = np.arange(14)/14
        f = .17
        v = -30*np.cos(2*np.pi*z[:,None])**2-35*np.cos(np.pi*x)**2
        v -= 30*np.cos(np.pi*(z[:,None]-x-f))**2
        a = np.arange(140,dtype=complex).reshape(14,10)
        a *= np.exp(.12j*a.real)
        op = m.matrix(g,f)-np.diag(g["kin"])
        ref = np.fft.fft2(np.fft.ifft2(a)*v)
        np.testing.assert_allclose(op@a.ravel(),ref.ravel(),atol=2.e-10)
        for i,k in enumerate(("vz","vx")):
            s = np.eye(2)[i]*1.e-5
            def get(direction):
                return m.setup(14,10,.5+direction*s[0],-1.2+direction*s[1],
                               "full",30.,30.,False,0.)["kin"]
            np.testing.assert_allclose(g[k],(get(1)-get(-1))/2.e-5,atol=1.e-8)

    def test_separable_projection_and_mirror(self):
        from . import model as m
        def run(geom,sign=1,shift=0.,scale=1):
            return m.evolve(10,8,.35*sign,-.56*sign,geom,20.,30.,.5,1,
                            512*scale,.2/scale,sign,shift,"matched")
        for law in ("wave","local"):
            a,b = run("full")[law],run("full",-1)[law]
            np.testing.assert_allclose(a["position"],-np.array(b["position"]),atol=1.e-8)
            self.assertLess(a["norm_error"],1.e-8)
            self.assertLess(a["energy_error"],1.e-7 if law=="local" else .15)
        u = run("full",scale=4)
        self.assertLess(u["map_error"],run("full")["map_error"])
        self.assertLess(u["wave"]["energy_error"],.02)
        self.assertLess(abs(run("full",shift=10.)["wave"]["position"][0][0]
                            - run("full")["wave"]["position"][0][0]),1.e-8)
        self.assertAlmostEqual(run("projected")["wave"]["position"][0][1],0.)
        self.assertGreater(run("projected")["eta"],0.)
        self.assertLess(run("projected")["eta"],1.)
        self.assertAlmostEqual(run("axial")["wave"]["position"][0][0],
                               run("bare")["wave"]["position"][0][0],places=8)
