import unittest

import numpy as np


class AxialTest(unittest.TestCase):
    def test_idle_limit(self):
        from . import vibration as v
        control = v.t.forecast(0.,0.,0.)
        rows, _, _, _ = v.predict(12.5, 0., 0., "off", 0., 8)
        for k,r in rows.items():
            raw = control["panels"].get(k,control["returns"]["undo/prior"])
            np.testing.assert_allclose(r,raw,atol=2e-13)
        self.assertEqual(v.summary(rows, np.zeros(16))[-6:], [21,0,0,21,0,0])

    def test_shared_event_relabel(self):
        from . import vibration as v
        r = (14.25,.085,.02,"shared",.04,10)
        before = v.predict(*r)
        after = v.predict(*r,labels=True)
        for k in before[0]:
            np.testing.assert_allclose(before[0][k],after[0][k],atol=1.e-11)
        np.testing.assert_allclose(before[1],after[1],atol=1.e-11)
        self.assertGreater(before[2],0.)
        self.assertGreater(abs(before[0]["long"][6]-1),.01)
        self.assertGreater(np.max(abs(before[0]["1D"]-v.predict(*r,wrong=True)[0]["1D"])),1.e-4)

    def test_motional_phase(self):
        from . import vibration as v
        a = v.predict(12.5,.075,0.,"spin",.05,10)
        b = v.predict(12.5,.075,0.,"shared",.05,10)
        self.assertGreater(np.max(abs(a[0]["long"]-b[0]["long"])),1.e-6)
        self.assertLess(a[2],.03)
        self.assertLess(a[3],1.e-11)
        with self.assertRaises(ValueError):
            v.reduce([])
