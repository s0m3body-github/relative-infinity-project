from unittest import TestCase
import numpy as np
from . import return_path as rp


class Return(TestCase):
    def test_scale_phase(self):
        for r in (1,2):
            spec = rp.count_chip(r,0)
            for k in (104,113,120):
                a = rp.count_trial(spec,k,1.)
                b = rp.count_trial(spec,k,0.)
                self.assertLess(a["copy_error"],1e-10)
                self.assertLess(a["kernel_error"],1e-10)
                self.assertAlmostEqual(sum(a["position"]),1.)
                self.assertGreater(b["copy_error"],.1)
                self.assertLess(abs(a["norm"]-1),1e-10)

    def test_entangled(self):
        # A projective readout of orthogonal states need not disturb either alone.
        x = np.eye(2)/np.sqrt(2.)
        p = rp.recover(x,[np.diag([1.,0.]),np.diag([0.,1.])])
        self.assertAlmostEqual(p["best"],.5)
        self.assertAlmostEqual(p["average"],1.)
        self.assertAlmostEqual(p["blank"],1.)

    def test_no_signal(self):
        x = np.eye(3)/np.sqrt(3.)
        p = rp.recover(x,[np.eye(3)*.6,np.eye(3)*.8])
        self.assertAlmostEqual(p["best"],1.)
        self.assertAlmostEqual(p["average"],1.)
        self.assertLess(p["inverse"],1.)

    def test_collective(self):
        for r in (1,2):
            chip = rp.joint_chip(r)
            self.assertLess(chip.audit["mesh"],1e-9)
            self.assertGreater(chip.n,0)
