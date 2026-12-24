import unittest
import numpy as np
from . import poles as p


class Poles(unittest.TestCase):
    def test_poles(self):
        dates,backend,x=p.inputs()
        self.assertEqual(len(dates),47)
        self.assertEqual(np.isfinite(x[:,0]).sum(),29)
        self.assertEqual(list(backend).count("BON"),9)
        self.assertEqual(x[23,5],0)
        q=p.view(dates,[99.41,104.,249.],45.,2.17)
        np.testing.assert_allclose(q[:,1]-q[:,0],18.82)
        self.assertTrue(q[0,1]>12 and q[-1,1]<-4)
        self.assertAlmostEqual(p.motion("drift","reference"),2.04,delta=.03)
        self.assertTrue(2.1<p.motion("fixed","reference")<2.3)
        w=p.partition(0,dates,backend)
        self.assertEqual(w.sum(),14)
        self.assertFalse(any(backend[w]=="PUPPI"))
        self.assertEqual(sum((~p.partition(j,dates,backend)).sum() for j in range(6,53)),47)
        with self.assertRaises(ValueError):
            p.reduce([])

    def test_interval_without_motion(self):
        # Even unlimited freedom in sightline cannot close the two-pole gap.
        x=np.array([[-5.,.1,.1,15.,.1,.1],[-5.,.1,.1,17.,.1,.1]])
        q=p.bound(x)
        self.assertAlmostEqual(q["required_scale"],5.)
        self.assertFalse(q["two_errors"])
