"""Adversarial tests for the unchanged J0651 survey and simultaneous inputs."""
from copy import deepcopy
import unittest
import numpy as np
from . import brown as r


class Brown(unittest.TestCase):
    def test_change_in_mass_box_or_storage_invalidates_comparison(self):
        old = r.simulator.evaluate("ideal",r.CASE)[0]
        self.assertTrue(r.same(old,"ideal"))
        for key in ("brown_optical_calibration","frozen_delayed_fraction","spin_range"):
            bad = deepcopy(old)
            bad[key] = {"brown_optical_calibration":list(map(list,r.c.BROAD)),
                        "frozen_delayed_fraction":.06,"spin_range":[0,1.1]}[key]
            self.assertFalse(r.same(bad,"ideal"))
        self.assertGreater(old["brown_compressed_enclosure"][0],r.band()[1])
        self.assertTrue(old["witness_in_original_optical_box"])

    def test_three_evaluations_and_full_spin_interval(self):
        for name in r.b.MATERIAL:
            for z in (-2,0,2):
                state = [v+z*e for v,e in r.BOX]
                rows = np.array([state])
                ref,power,f,k = r.vector(rows,name)
                l,h = r.spin_window(ref,power,f,*r.band())
                for spin in (0.,.25,.68,1.):
                    p = r.scalar(state,spin,name)
                    self.assertAlmostEqual(ref[0]/(1-spin*f[0]),p["reference"],places=10)
                    self.assertAlmostEqual(power[0]*p["reference"],p["rate"],places=10)
                    self.assertEqual(l[0]<=spin<=h[0],p["both"])
                    if name=="577":
                        box = r.enclose(state,spin,r.F(0))
                        for key,value in (("reference",p["reference"]),("rate",p["rate"]),("k1",k[0])):
                            self.assertLessEqual(float(box[key].low)-1e-10,value)
                            self.assertGreaterEqual(float(box[key].high)+1e-10,value)

    def test_separate_feasible_spins_need_not_intersect(self):
        lo,hi = r.spin_window(np.array([-8.5]),np.array([.85]),np.array([.2]),-9.5,-8.4)
        self.assertGreater(lo[0],hi[0])
        self.assertEqual(r.b.MATERIAL["577"],r.c.orbits.ECLIPSE)
        self.assertIsNone(r.b.interval(r.ELEVEN))
