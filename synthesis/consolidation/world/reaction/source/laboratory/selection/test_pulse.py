"""Transfer, paths, population and signed phase controls."""
import unittest
from math import pi
import numpy as np
from foundations.five_dimensional_model.clock_and_fall.ring.timing import bragg_exchange
from . import pulse as q
from . import bounds


class OpticalResponse(unittest.TestCase):
    def test_on_resonance_and_free_propagation(self):
        v = np.array([-.002,0.,.002])
        a,b = q.pulse(v,pi/2,30,96,.37)
        c,d = bragg_exchange.pulse((1.+0j,0j),pi/2,.37)
        self.assertAlmostEqual(a[1],c,places=11)
        self.assertAlmostEqual(b[1],d,places=11)
        np.testing.assert_allclose(abs(a)**2+abs(b)**2,1.,atol=2.e-13,rtol=0.)
        x,y = q.pulse(v,0.,200,96)
        np.testing.assert_allclose(x,1.,atol=2.e-13)
        np.testing.assert_allclose(y,0.,atol=2.e-13)
        self.assertAlmostEqual(abs(b[0]),abs(b[2]),places=12)

    def test_path_products_and_recoil(self):
        v = np.linspace(-.003,.003,17)
        split = q.pulse(v,pi/2,30,128)
        mirror = q.pulse(v,pi,60,128)
        for n in (4,52):
            w = q.fringe(n,split,mirror,split)
            p = abs(split[1])**2
            ideal = 4*p*(1-p)*abs(mirror[1])**(2*(n-1))
            np.testing.assert_allclose(w[1],ideal,atol=1.e-12)
            np.testing.assert_allclose(w[0],-w[1],atol=1.e-12)
            self.assertAlmostEqual(w[1,8].real,1.,places=11)
            self.assertEqual(bounds.phase.bragg_outputs(2,n),bounds.phase.bragg_outputs(0,n))
        alt = q.fringe(4,q.pulse(v,pi/3,30,128),mirror,split)
        self.assertGreater(np.max(abs(alt.imag)),1.e-5)

    def test_detected_phases_and_placement(self):
        a = np.array([[[.08,.12],[.03,.04]],[[1.,1.],[2.,2.]],[[.03,.03],[.1,.1]]])
        w = np.array([[-.1,-.1],[.2,.2]])
        y = q.read(a,w,13)
        np.testing.assert_allclose(y,13*np.array([.065,-1.,-.07]),atol=1.e-12)
        np.testing.assert_allclose(y,q.read(a,w*np.exp(.3j),13))
        with self.assertRaises(ValueError):
            q.read(a,0*w,1)

    def test_velocity_path_against_direct_integration(self):
        v = np.array([-.004,0,.002])
        for c in ("wide","upper","lower"):
            x = q.path(.089483193,c,.38,v,64)
            np.testing.assert_allclose(x[0],bounds.phases(.089483193,.38,v,64,4,c),atol=1.e-10)

    def test_population_and_selection(self):
        r = q.optics("pair",0,"lo")
        for p,a in zip(q.POP,r["prepared"],strict=True):
            self.assertAlmostEqual(a,p,places=8)
        self.assertGreater(r["mass"],0.)
        self.assertLess(r["mass"],1.)
        self.assertLess(r["gain"]["52"],r["gain"]["4"])
        self.assertAlmostEqual(r["velocity_mm_s"]["4"][0],0.,places=9)
        self.assertLess(r["velocity_mm_s"]["4"][1],2.)

    def test_bias_can_prevent_population_preparation(self):
        beam = q.optics("train",4,"lo")
        self.assertIn("4",beam["weights"])
        self.assertIn("52",beam["weights"])
        self.assertIsNone(beam["areas"][0])
        self.assertNotIn("0.25",beam["weights"])
        self.assertGreater(beam["minimum_fast"][0],.25)
        self.assertLessEqual(beam["minimum_fast"][0],beam["minimum_fast"][1])
