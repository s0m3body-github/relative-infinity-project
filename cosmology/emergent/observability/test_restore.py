"""Restrictions on the retained state, charge, impulse and decoder."""
import unittest
import numpy as np
from . import restore as r, restore_score as s


class Restore(unittest.TestCase):
    def setUp(self):
        self.model,x,_ = r.solver("space")
        self.base = r.attach(.15*np.sin(x*np.pi/4),.004*np.cos(x*np.pi/8),"a","moving")

    def test_deadline(self):
        a,b = r.station(self.base,self.model,"free",0)
        np.testing.assert_allclose(a[0],self.base[0]+66.375*self.base[1])
        np.testing.assert_allclose(a[4],66.375)
        self.assertAlmostEqual(b["work"],0.)

    def test_account(self):
        a,b = r.station(self.base,self.model,"moving",0)
        self.assertFalse(b["blocked"])
        self.assertGreater(b["gross"],0.)
        np.testing.assert_allclose(a[1]+a[3],self.base[1],atol=2.e-15)
        self.assertGreater(abs(a[5]-self.base[5]).max(),1.e-6)
        c = r.after(a,a[:2])
        self.assertGreater(c[4].min(),a[4].max())
        d,z = r.station(c,self.model,"moving",1)
        self.assertFalse(z["blocked"])
        self.assertGreater(d[4].min(),c[4].max())

    def test_hidden(self):
        a,b = r.station(self.base,self.model,"moving",0)
        phi,l,psi,m,y,j = self.base
        c,z = r.station((phi+np.pi,l,psi+np.pi,m,y,j),self.model,"opposite",0)
        for i in range(6):
            np.testing.assert_allclose(c[i]-a[i],np.pi if i in (0,2) else 0.,atol=2.e-12)
        self.assertAlmostEqual(z["work"],b["work"])

    def test_receiver(self):
        self.assertEqual(s.decision(-.14,"p","moving",1.e-6),[1,1])
        self.assertEqual(s.decision(s.THRESHOLD,"n","free",1.e-6),[0,1])
        self.assertEqual(s.decision(-.14,"n","opposite",1.e-6),[1,1])
        self.assertEqual(s.decision(-.14,"n","moving",1.e-6),[0,0])
