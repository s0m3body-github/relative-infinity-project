import unittest
import numpy as np
from . import pulse as q


class Pulse(unittest.TestCase):
    def test_instant(self):
        for j in q.STATES:
            x,z=q.start(j,1,16,8)
            i=len(x)//2
            power=abs(z)**2
            self.assertAlmostEqual(float(np.sum(power[:,:,i])),2*abs(q.W)**2,13)
            self.assertAlmostEqual(float(np.sum(power[0,:,i]-power[1,:,i])),q.current(1),13)
            ref=q.start(0,1,16,8)[1]
            np.testing.assert_allclose(z.sum(axis=1),ref.sum(axis=1),rtol=0.,atol=5.e-15)

    def test_branch(self):
        for j in range(1,8):
            self.assertEqual(q.coefficient(j,1),-q.coefficient(j,-1))
            self.assertAlmostEqual(q.coefficient(j,1),-q.coefficient(-j,1).conjugate())
        self.assertEqual(q.coefficient(8,1).real,0.)
        self.assertEqual(q.coefficient(0,-1),0.)

    def test_exact_threshold(self):
        self.assertEqual(q.classify(1.,.1,1.1),"pass")
        self.assertEqual(q.classify(1.,.1,.95),"open")
        self.assertEqual(q.classify(1.,.1,.8),"miss")
        self.assertEqual(q.distinguish(2.e-6,0.),"miss")
        self.assertEqual(q.distinguish(3.e-6,1.e-7),"pass")

    def test_cross_method(self):
        v=q.evolve(3,-1,"a512",1/3)
        w=q.evolve(3,-1,"f128",1/3)
        self.assertLess(float(np.max(abs(np.asarray(v["Z"])-w["Z"]))),1.e-6)
