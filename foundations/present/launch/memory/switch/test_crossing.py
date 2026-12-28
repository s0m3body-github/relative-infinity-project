import unittest

import numpy as np

from .crossing import Track, E0, NoCrossing, along, timed, project, interpret


class Crossings(unittest.TestCase):
    def setUp(self):
        self.x=np.arange(48,dtype=float).reshape(3,16)
        self.w=np.diag(np.repeat(np.arange(1,9)*.01,2))

    def test_derivative_and_boundaries(self):
        for kind in ("cubic","quintic","loop"):
            t=Track(kind,self.w)
            g,d=t.profile(.28)
            self.assertAlmostEqual(d,(t.profile(.280001)[0]-t.profile(.279999)[0])/2e-6,7)
            self.assertEqual(t.profile(0.),(0.,0.))
            self.assertEqual(t.profile(1.),(float(kind!="loop"),0.))
        with self.assertRaises(ValueError):
            Track("loop",2*np.eye(16))

    def test_conserved_actions(self):
        for kind in ("cubic","quintic","loop"):
            t=Track(kind,self.w)
            expected=.5*np.sum(self.x*(self.x@self.w),axis=1)*(kind!="loop")
            for solve in (along,timed):
                a=solve(self.x,t,2.,256)
                np.testing.assert_allclose(a.work,expected,atol=2e-5,rtol=0.)
                self.assertLess(max(abs(a.defect)),2e-5)
                self.assertLess(max(a.time),2.)

    def test_trigger_and_work(self):
        t=Track("cubic",self.w)
        a=timed(self.x,t,1.,128)
        b=timed(self.x,t,1.,128,mass=4.,length=.5*np.sqrt(2*E0))
        np.testing.assert_allclose(a.time,b.time,atol=1.e-10,rtol=0.)
        # This control is action-preserving. Force the test to see rate errors too.
        nontrivial=Track("cubic",np.diag(np.tile([.1,0.],8)))
        one=timed(self.x,nontrivial,1.,128)
        same=timed(self.x,nontrivial,1.,128,mass=4.,length=.5*np.sqrt(2*E0))
        wrong=timed(self.x,nontrivial,1.,128,mass=4.,length=2*np.sqrt(2*E0))
        np.testing.assert_allclose(one.work,same.work,atol=1.e-6,rtol=0.)
        self.assertGreater(min(wrong.time),3.9)
        self.assertGreater(max(abs(wrong.work-one.work)),10.)
        np.testing.assert_allclose(a.work,b.work,atol=1.e-7)
        c=timed(self.x,t,1.,128,react=False)
        self.assertTrue(np.all(interpret(project(c))==-1))
        self.assertGreater(max(abs(c.defect)),100.)
        self.assertTrue(np.all(interpret(project(a))==0))
        d=along(self.x,Track("loop",self.w*0),1.,128)
        self.assertTrue(np.all(project(d)==0))
        self.assertAlmostEqual(d.time[0],1.)

    def test_small_reserve(self):
        with self.assertRaises(NoCrossing):
            along(self.x,Track("cubic",-self.w),1.,128,energy=1.)
