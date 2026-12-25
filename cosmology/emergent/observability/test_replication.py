"""Station clocks, unchanged inputs and reciprocal interaction in the separate solver."""
import unittest
import numpy as np
from . import replica, replication as r


class Replication(unittest.TestCase):
    def test_idle_controller(self):
        z = np.zeros(48*8)
        start = (z,z,z,z,z,z+24.)
        state,delay = replica.station(8,0,24,start)
        self.assertAlmostEqual(delay,.125,places=11)
        self.assertAlmostEqual(state[4].min(),66.375,places=11)
        self.assertEqual(start[4].max(),0.)
        state,delay = replica.station(8,1,24,r.after(state,z,z))
        self.assertAlmostEqual(delay,.125,places=11)
        self.assertAlmostEqual(state[4].min(),144.625,places=11)

    def test_gate_balance(self):
        z = np.zeros(48*8)
        start = (np.linspace(-2,2,len(z)),z,z,z,z,z+24.)
        post,slack = replica.station(8,0,24,start)
        self.assertGreater(slack,0.)
        d = r.exchange(start,post,8)
        self.assertLess(d["energy"],1e-10)
        self.assertLess(d["angular"],1e-12)
        self.assertGreater(abs(post[5]-start[5]).max(),1e-6)

    def test_wave_symmetry(self):
        v = np.ones(8*48)
        x = replica.shot(8,1)
        y = replica.shot(8,-1,v*np.pi)
        self.assertLess(abs(x[0]-y[0]).max(),1e-10)
        self.assertLess(abs(x[2]-y[2]).max(),1e-10)
