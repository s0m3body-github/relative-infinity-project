"""Observer and transport checks for the time stretching forecast."""
import unittest
from . import slow_history as h,carrier as c
import numpy as np


class History(unittest.TestCase):
    def test_original_steps(self):
        for factor in (1,2):
            r = h.replay("full",factor,24,4)
            self.assertLess(r["charge"],1.e-10)
            if factor==1:
                self.assertLess(r["same"],5.e-13)

    def test_static(self):
        r = h.replay("fixed",4,24,4)
        control = c.initial(24,"base","low",0.,.5)
        for _ in range(16):
            h.prescribed(control.z,control.phi,control.phi,24,1,0,control.z.copy())
            for i in range(1,24):
                h.prescribed(control.z,control.phi,control.phi,24,1,0,control.z.copy())
        self.assertAlmostEqual(r["signals"][-1,0],control.z[0,:,24*24].sum(),delta=1.e-10)

    def test_matched_and_fixed(self):
        t = np.arange(0.,961.,.25)
        # Linear chirp with time stretched fourfold, evaluate the same two emission stages.
        init = t[t<=240]
        ref = np.stack((init+.0004*init**2,.8*(init+.0004*init**2)))
        slow = np.stack((t+.0001*t**2,.8*(t+.0001*t**2)))
        a = h.events(init,ref,init,ref,1,48)
        b = h.events(t,slow,init,ref,4,192)
        f = h.events(t,slow,init,ref,4,48)
        self.assertAlmostEqual(a["line"],b["line"],delta=1.e-8)
        self.assertGreater(b["line"],f["line"])
        self.assertAlmostEqual(b["clock14"],0.,delta=1.e-10)

    def test_closed_replay(self):
        row = h.trial("full_1_24")
        self.assertLess(row["same"],5.e-11)
        self.assertLess(row["old"],5.e-10)
