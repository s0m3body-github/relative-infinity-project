"""Independent old-law replay and finite-ring counterexample before the new sweep."""
import unittest
from . import scalar_speed as s
from . import scalar_inertia as old


class Speed(unittest.TestCase):
    def test_fixed_energy_and_old_momentum(self):
        ref = old.moving(.6,.5,128,48,.01)
        new = s.sample((.6,),.5,128,48,.01,.5)
        for k in ("E","P","source","Q"):
            self.assertAlmostEqual(ref[k],new[k],delta=2.e-10)
        pair = [s.sample((.6,),.5,128,48,0.,v) for v in (.5,1.)]
        self.assertAlmostEqual(pair[0]["E"],pair[1]["E"],delta=2.e-11)
        self.assertAlmostEqual(pair[0]["E"],2.23816110123,delta=2.e-9)

    def test_pressure_breaks_exact_equality(self):
        r = s.boost((.6,.85),.5,128,48,2**(-.5))
        self.assertLess(r["boundary"],-1.e-4)
        self.assertAlmostEqual(r["M"]-r["S"],2*r["boundary"],delta=3.e-8)
        self.assertGreater(r["ratio"],1.)

    def test_mechanical_zero_on_long_ring(self):
        r = s.boost((.85,),s.m.INFERRED,768,48,2**(-.5))
        self.assertAlmostEqual(r["ratio"],1.,delta=2.e-9)
        self.assertGreater(r["S"],r["E"])

    def test_old_field_step(self):
        a,b = old.launch(.6,.5,128,24,.000075)
        clone = a.z.copy(),a.phi.copy(),a.pi.copy()
        old.c.advance(a,24)
        s.evolve(*clone,24,b.kappa+.5*old.c.OMEGA**2,.5,old.c.OMEGA,24,1)
        for x,y in zip(clone,(a.z,a.phi,a.pi)):
            self.assertLess(abs(x-y).max(),2.e-12)
