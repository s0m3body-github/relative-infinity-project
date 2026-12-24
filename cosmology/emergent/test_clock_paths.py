"""An internal clock comparison includes elapsed phase and a causal signal."""
import unittest
import numpy as np
from . import clock_paths as q


class Records(unittest.TestCase):
    def test_constant_speed_meeting(self):
        time = np.arange(0.,260.,.25)
        x = np.array([.25*time,-.25*time])
        phase = np.array([.6*time,.8*time])
        r = q.meeting(time,x,phase,[.6,.8],128)
        self.assertAlmostEqual(r["time"],256.)
        self.assertAlmostEqual(r["normalized"],0.,places=9)
        self.assertAlmostEqual(r["arrival"][0]["factor"],1.25/.75,places=10)

    def test_same_clock(self):
        state,ref = q.release((.60,.60),.25,128,.0037418,24)
        q.c.advance(state,24)
        pos,z,_ = q.read(state)
        self.assertAlmostEqual(pos[0],-pos[1],places=9)
        self.assertLess(abs(z[0]-z[1]),1.e-10)

    def test_drive_changes_mass_only(self):
        state,_,_ = q.d.prepare(q.p.BASE,0.,0.,128,24)
        q.step(state.z,state.phi,state.pi,24,0.,0,48,128.,.001)
        self.assertLess(np.max(abs(state.phi)),1.e-13)
        self.assertLess(np.max(abs(state.pi)),1.e-13)
        np.testing.assert_allclose(q.c.charge(state),4*np.array(q.p.BASE),atol=2.e-8)
