"""Prediction tests for the two local currents, before testing a general launch."""
import unittest
import numpy as np
from . import motion as m


class Motion(unittest.TestCase):
    def test_one_link_and_inverse(self):
        x = m.grid(12,5)
        z = np.zeros((2,len(x)),complex)
        z[0,len(x)//2] = 1+2j
        step = m.stepper(12,.3)
        f = step(z)
        self.assertEqual(np.count_nonzero(f[:,abs(x)>1/12]),0)
        np.testing.assert_allclose(m.stepper(12,.3,reverse=True)(f),z,atol=1.e-13)

    def test_same_rest(self):
        x = m.grid(36,55)
        a = .62
        u = m.profile(x,a,0,0.)
        for d in (0.,1/3,1.):
            np.testing.assert_allclose(m.profile(x,a,0,d),u,atol=1.e-14)
            w = m.observe(x,u,d)
            self.assertAlmostEqual(w["Q"],4*a,places=7)
            self.assertAlmostEqual(w["E"],4*np.sin(a),places=6)
            self.assertAlmostEqual(w["weight"],w["E"],places=6)
            self.assertAlmostEqual(w["P"],0.)

    def test_energy_current(self):
        x = m.grid(36,52)
        for d in (0.,1/3,1.):
            z = m.profile(x,.6,.4,d)
            w = m.observe(x,z,d)
            self.assertAlmostEqual(w["Q"],2.4,places=7)
            self.assertAlmostEqual(w["flux"]/w["E"],.4/np.hypot(1,.4),places=6)
            if d==0.:
                self.assertAlmostEqual(w["flux"],w["P"])
                self.assertAlmostEqual(w["E"]**2-w["P"]**2,(4*np.sin(.6))**2,places=5)
            else:
                self.assertGreater(w["P"]-w["flux"],.01)

    def test_phase_and_kick(self):
        for d in (0.,1.):
            t = m.run(str(d),"0.60","branch/0.4","36",duration=6)
            self.assertLess(abs(t["speed_error"]),.001)
            self.assertLess(abs(t["clock_error"]),.001)
            self.assertGreater(t["coherent"],.999)
            self.assertLess(t["charge_error"],1.e-10)
            k = m.run(str(d),"0.60","push/0.4","24",duration=6)
            self.assertLess(abs(k["P"]-t["P"]),2.e-6)
            self.assertLess(abs(k["initial_current"]),1.e-8)
            self.assertGreater(abs(k["speed"]),.02)

    def test_reversal(self):
        row = m.run("0","0.60","undo/0.4","20",duration=6)
        self.assertGreater(row["reunion"],1-1.e-10)
        self.assertLess(abs(row["end"]["X"]),1.e-9)
