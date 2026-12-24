"""Check the exact optical domain, independent optimizer and clock isolation."""
import unittest
from unittest.mock import patch
import numpy as np
from . import matched as m


class Matched(unittest.TestCase):
    def test_domain_and_round_trip(self):
        for box in m.BOXES:
            for a in (.00001,.25,.5,.75,.99999):
                for b in (.00001,.5,.99999):
                    u=np.array([b,1-a,a,.04,.05,30.,31.,32.,.27,b,a])
                    th,k=m.decode(u,box,"circular")
                    state=m.h.r.b.geometry(th[9],k,*th[:3])
                    for z,(value,width) in zip((*state,th[9]),m.h.BOXES[box],strict=True):
                        self.assertLessEqual(abs(float(z)-float(value)),2*float(width)+1.e-9)
                    self.assertTrue(220<k<500)
                    self.assertEqual(th[8],m.r.delay(th[9],k))
                    v=m.encode(th,k,box)
                    np.testing.assert_allclose(np.delete(u,8),np.delete(v,8),atol=5.e-7)

    def test_reconstruct_and_protect(self):
        rec=m.s.RECORDS[0]
        self.assertEqual(rec["name"],"nominal/5/roche")
        g=m.r.fits.model()
        data,held,params,_=m.old.train(g,m.s.RECORDS[1])
        self.assertGreater(int(held.sum()),0)
        v=m.encode(np.array(rec["theta"]),rec["k2"],"brown")
        with patch.object(m.r,"evaluate",side_effect=AssertionError("clock leakage")), \
             patch.object(g.orbit,"forecast",side_effect=AssertionError("clock leakage")), \
             patch.object(m,"read_clock",side_effect=AssertionError("clock leakage")):
            a=m.residual(v,data,params,"brown","fitted")
            data.y[held]+=10
            data.sd[held]*=2
            np.testing.assert_array_equal(a,m.residual(v,data,params,"brown","fitted"))
        old=m.r.evaluate(np.array(rec["theta"]),rec["k2"])
        z=m.read_clock(rec["theta"],rec["k2"],95)
        for key in m.r.o.LAWS:
            self.assertAlmostEqual(old["rates"][key]["signed"],z["rates"][key]["signed"],places=9)
        sync=m.read_clock(rec["theta"],rec["k2"],100)
        self.assertAlmostEqual(sync["rates"]["transport"]["signed"],
                               sync["rates"]["prompt"]["signed"],places=8)
        self.assertLess(sync["rates"]["prompt"]["signed"],z["rates"]["prompt"]["signed"])

    def test_two_independent_methods(self):
        g=m.r.fits.model()
        rec=m.s.RECORDS[0]
        data,_,params,_=m.old.train(g,rec)
        with m.d.surface(g,(100,100)):
            for method in ("trf","lbfgs"):
                v=m.solve(g,data,params,"brown","circular",
                          np.array(rec["theta"]),rec["k2"],method)
                self.assertTrue(v["success"])
                self.assertAlmostEqual(v["k2"],312.559,delta=1.)
                self.assertAlmostEqual(v["cost"],573.104,delta=.1)
