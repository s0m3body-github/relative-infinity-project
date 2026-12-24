"""Specify the matched controls before changing the time integrator interface."""
import unittest
import numpy as np


class TestHistory(unittest.TestCase):
    def test_orders(self):
        from .paths import policies
        laws = policies()
        x = np.array([-3, 0, 3.])
        for name, joint in laws.items():
            w = [0,1,0] if name == 'nominal' else [.25,.5,.25]
            self.assertTrue(np.all(joint >= 0))
            np.testing.assert_allclose(joint.sum(axis=0),w)
            np.testing.assert_allclose(joint.sum(axis=1),w)
        a,b = laws['cycle'],laws['reverse']
        np.testing.assert_array_equal(a,b.T)
        self.assertAlmostEqual(x @ (a-b) @ x,0.)
        np.testing.assert_allclose((a+b)/2,laws['undirected'])
        self.assertEqual(a[0,1],.25)
        self.assertEqual(a[1,2],.25)
        self.assertEqual(a[2,0],.25)

    def test_continuation(self):
        from .... import dynamics as c
        from .paths import split
        g=c.grid(10,8,2,2,.75,.15,20.,30.)
        e,U,_=c.prepare(g,5,12)
        for method,rate in [('local',.2),('wave',768)]:
            for n in (1,3):
                # Stop at an integer winding, resume and compare every frame.
                args=e[:2],U[:,:,:2],.18
                full=c.evolve(g,*args,list(range(1,2*n+1)),method,rate,locked=1600,capture=True)
                pair=split(g,{0:g},*args,n,method,rate,1,1600)[0]
                for key in ('density','centres','side','states','phase'):
                    np.testing.assert_allclose(full[key],pair[key],atol=2e-10,rtol=0.)
                self.assertLess(pair['error'],1e-8)
                np.testing.assert_allclose(pair['work'],0.,atol=1.e-12)

    def test_work_and_causality(self):
        from .... import dynamics as c
        from .paths import split
        g=c.grid(10,8,2,2,.75,.15,20.,30.)
        h=c.grid(10,8,2,2,.75,.15,20.,30.9,offset=g.offset)
        e,u,_=c.prepare(g,5,12)
        for law,rate in [('wave',768),('local',.2)]:
            branches=split(g,{0:g,3:h},e[:2],u[:,:,:2],.18,1,law,rate,1,1600)
            a,b=branches[0],branches[3]
            np.testing.assert_array_equal(a['states'][:2],b['states'][:2])
            self.assertGreater(np.linalg.norm(a['states'][-1]-b['states'][-1]),1e-6)
            v=b['states'][1].reshape(-1,2)
            v=v/np.linalg.norm(v,axis=0)
            expected=np.sum(v.conj()*((c.operator(h)-c.operator(g))@v),axis=0).real
            np.testing.assert_allclose(b['work'],expected,rtol=0,atol=1e-10)
            self.assertTrue(np.all(b['work']<=0.))
            # Sharing a prefix cannot allow one suffix to overwrite another.
            alone=split(g,{3:h},e[:2],u[:,:,:2],.18,1,law,rate,1,1600)[3]
            np.testing.assert_array_equal(alone['states'],b['states'])

    def test_readout_orientation(self):
        from .analysis import reflect
        v=np.arange(75.).reshape(3,25)
        row=dict(data=dict(first=[1.,2.,3.],action=[2.,4.,6.],
                           left=v.tolist(),right=(v+9).tolist(),normal=(v+2).tolist(),
                           broad=v.tolist(),mass=[4.,5.,6.]),tail=.002,weight=1.)
        w=reflect(row)
        np.testing.assert_array_equal(w['data']['right'],v[:,::-1])
        np.testing.assert_array_equal(w['data']['first'],[-1.,-2.,-3.])
        self.assertEqual(row,reflect(w))
