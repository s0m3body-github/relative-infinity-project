import unittest

from . import capture as a


class Capture(unittest.TestCase):
    def test_examples(self):
        for i in range(3):
            y,m,e,c,probes = a.prepare(a.SAMPLES[i],(0.,0.),(0.,0.),0.,True)
            self.assertEqual(len(y),713)
            self.assertEqual(len(e),710)
            self.assertEqual(len(probes),352)
            self.assertEqual(a.s.words(172+i),[[1,1],[0,1],[0,0]][i])

    def test_read(self):
        self.assertTrue(a.guard()["safe"])
        self.assertEqual(a.s.actual(173),a.s.G[172]-a.s.RHO)

    def test_contact(self):
        import numpy as np
        y,m,e,c,pr = a.prepare(a.SAMPLES[1],(0.,0.),(0.,0.),0.,False)
        for k in c:
            y[k,0] = 10
        a0 = y.ravel()
        f = a.derivative(0.,a0,m,e[e[:,0]!=1],e[e[:,0]==1],c,10.,1.5).reshape(y.shape)
        self.assertTrue(np.allclose(f[c,1],0.))
        for k in c:
            self.assertAlmostEqual(f[k,0].real,1.)
