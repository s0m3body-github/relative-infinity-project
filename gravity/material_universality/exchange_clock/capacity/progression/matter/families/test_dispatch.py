"""Names may coincide between the weak-force scan and the full material laws."""
import unittest
import numpy as np


class Routing(unittest.TestCase):
    def test_fractional_action_and_half_force_are_distinct(self):
        from . import law
        from .. import action, mercury
        x=np.array([1.,0.,0.])
        v=np.array([.012,.03,.004])
        args=(x,v,.002,1.)
        for name in law.NEW:
            np.testing.assert_array_equal(mercury.correction(name,*args,equation=law.flow),
                action.exact_difference(name,*args,equation=law.flow))
        old=mercury.correction("half",*args,scale=mercury.SCALE["half"])
        np.testing.assert_array_equal(old,action.first_order(*args)/2)
        self.assertFalse(np.array_equal(old,mercury.correction("half",*args,equation=law.flow)))
        with self.assertRaises(ValueError):
            mercury.correction("half",*args,scale=.5,equation=law.flow)

    def test_observed_errors_and_covariance(self):
        from ..compare import match_inputs
        a=dict(measured=[1.,2.],errors=[2.,3.],covariance=[[4.,.25],[.25,9.]])
        b=dict(a,covariance=[[4.,np.nextafter(.25,1.)],[np.nextafter(.25,1.),9.]])
        self.assertEqual(match_inputs(a,b),1)
        for changed in (dict(measured=[np.nextafter(1.,0.),2.]),dict(errors=[2.,3.01]),
                        dict(covariance=[[4.,.251],[.251,9.]]),
                        dict(covariance=[[4.,.25],[.25,np.nextafter(9.,10.)]]),
                        dict(covariance=[[4.,0.],[0.,9.]])):
            with self.assertRaises(ValueError):
                match_inputs(a,dict(a,**changed))
