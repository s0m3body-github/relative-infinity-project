"""Measure the source torque without using the field at the cut."""
import json
from pathlib import Path
import unittest
import numpy as np
from . import response as s


class Torque(unittest.TestCase):
    def test_group_sum(self):
        for n in (16,32):
            weights = s.t.indices(n)[-1]
            group = s.groups(n)
            x = np.ones(group.shape)
            np.testing.assert_array_equal(s.bin_sum(group,x),weights)

    def test_recorded_histories(self):
        for packet in json.loads(Path(__file__).with_name("anchors.json").read_bytes()):
            n,w,shape,pl,normal,step,m,launch,rule = packet["key"].split("-")
            bank = s.bank(int(n),int(w),shape,pl,normal)
            z = s.compare(bank,int(n),step,int(m))
            series = z["curves"][s.NAMES.index(rule),:,s.r.LAUNCH.index(launch)]
            self.assertLess(z["inertia_error"],1.e-10)
            np.testing.assert_allclose(series,packet["trace"],atol=1.e-10,rtol=0,
                                       err_msg=packet["key"])

    def test_bearings(self):
        bank = s.bank(48,16,"product","four","axis")
        for m in (0,1):
            z = s.compare(bank,48,"half",m)
            x = z["curves"]
            self.assertLess(z["inertia_error"],1.e-10)
            self.assertLess(np.max(abs(x[:,:,2]+x[:,:,3])),1.e-10)
            self.assertLess(np.max(abs(x[:,:,:2])),1.e-10)
