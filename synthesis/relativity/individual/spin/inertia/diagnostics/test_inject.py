"""Controls for the paired synthetic velocity experiment."""
import unittest
import numpy as np
from . import inject as e


class VelocityRecovery(unittest.TestCase):
    def test_paired_cycles(self):
        cycles=np.array([20,12,20,7])
        flips,z=e.noise(cycles,18)
        other,x=e.noise(cycles[::-1],18)
        np.testing.assert_array_equal(flips,other[::-1])
        self.assertEqual(z,x)
        self.assertEqual(flips[0],flips[2])
        self.assertEqual(set(abs(flips)),{1.})
        self.assertEqual(e.noise(cycles,0)[1],0.)
        np.testing.assert_array_equal(e.noise(cycles,0)[0],np.zeros(4))

    def test_zero_noise_and_paired_frames(self):
        g=e.r.fits.model()
        a,b=[e.synthetic(g,7,342,0,radius) for radius in (5,7)]
        np.testing.assert_array_equal(a[0].names[a[0].use],b[0].names[b[0].use])
        for data,params,meta in (a,b):
            th=np.array(meta["theta"])
            self.assertEqual(th[8],e.r.delay(616.9,342))
            self.assertEqual(data.rv_centre,616.9)
            with e.d.surface(g,(95,95)):
                res,_=data.evaluate(th,342,params)
            self.assertLess(float(res@res),1.e-12)
            self.assertEqual(len(res),690)

    def test_decisions(self):
        self.assertEqual(e.decision(336,332,337),"correct")
        self.assertEqual(e.decision(337,342,337),"tie")
        self.assertEqual(e.decision(338,332,337),"wrong")
        self.assertEqual(e.decision(320,312,322),"correct")
        self.assertEqual(e.decision(None,312,322),"failed")
