"""A new orbit cannot change the paired split, station protocol or emission mapping."""
import unittest
import numpy as np


class CoupledOrbit(unittest.TestCase):
    def test_instrument_inputs_are_exact_but_predictions_allow_roundoff(self):
        from . import stellar as s
        import math
        for field in ("observed","sigma","predicted","z","pass"):
            one,two=s.lithium(),s.lithium()
            test=two["Darmstadt"]["add"]
            if field=="pass":
                test[field]=not test[field]
            else:
                test[field]=math.nextafter(test[field],math.inf)
            if field in ("predicted","z"):
                self.assertEqual(s.match_lasers(one,two),1.)
                test[field]+=1.e-10
            with self.assertRaises(ValueError):
                s.match_lasers(one,two)

    def test_reference_and_dynamic_substitution(self):
        from . import stellar as s
        from .. import star
        t=np.array([-2.,2.,11.,18.32,18.55])
        p=np.array(star.fit.START)
        saved=star.orbit(p,t)
        ref=s.history("gr",p,t)
        for k in ("sky","em","slope","v2","f"):
            np.testing.assert_allclose(ref[k],saved[k],atol=2e-7,rtol=2e-8)
        baseline=star.read(saved,"gr")[2]
        np.testing.assert_allclose(star.read(ref,"gr",clock_fn=s.action.rate)[2],baseline,
                                   atol=.0005,rtol=1.e-7)
        for law in s.PAIR:
            record=s.history(law,p,t)
            tick=star.read(record,law,clock_fn=s.action.rate)[2]
            shifted=star.read(record,law,True,clock_fn=s.action.rate)[2]
            np.testing.assert_allclose(tick,shifted,atol=1e-8,rtol=0.)
            self.assertLess(float(np.max(abs(record["closure"]))),1.e-9)
            if law=="add":
                self.assertGreater(float(np.max(abs(tick-star.read(saved,law)[2]))),.01)

    def test_conserved_energy_and_orbital_angular_momentum(self):
        from . import stellar as s
        from .. import star
        for name in s.action.LAWS:
            check=s.invariants(name,np.array(star.fit.START),2.e-12)
            self.assertLess(check["energy_drift"],1.e-12)
            self.assertLess(check["angular_fraction"],1.e-9)
        with self.assertRaises(ValueError):
            star.reduce([],None,laws=s.PAIR)

    def test_lithium_joint_endpoints(self):
        from . import stellar as s
        result=s.lithium()
        for row in result.values():
            self.assertEqual(row["gr"]["predicted"],0.)
            self.assertLess(abs(row["add"]["z"]),1.)
            self.assertLess(row["smooth"]["predicted"],row["add"]["predicted"])
            self.assertGreater(row["smooth"]["predicted"],0.)
