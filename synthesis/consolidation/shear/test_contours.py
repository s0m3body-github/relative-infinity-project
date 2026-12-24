import unittest
import numpy as np
from . import contours as c


class Lines(unittest.TestCase):
    def test_multiple_slices_and_signed_misses(self):
        points = np.array([[0,0],[2,0],[2,1],[1,1],[1,2],[2,2],[2,3],[0,3],[0,0]],float)
        self.assertEqual(c.section(points,1.5),[[0.,1.],[2.,3.]])
        self.assertEqual(c.section(points,.5),[[0.,3.]])
        self.assertEqual(c.section(points,-.01),[])
        for radius,expected,signed in [(-.1,.1,-.1),(1.2,.2,.2),(1.8,.2,-.2),(2.3,-.3,0.)]:
            self.assertAlmostEqual(c.clearance(radius,c.section(points,1.5)),expected)
            self.assertAlmostEqual(c.residual(radius,c.section(points,1.5)),signed)

    def test_archived_coordinates_and_units(self):
        for label,points in c.release().items():
            self.assertTrue(np.all(points[:,0]>1))
            self.assertTrue(np.all(points[:,0]<2))
            self.assertTrue(np.all(points[:,1]>5))
            self.assertTrue(np.all(points[:,1]<20))
            self.assertGreater(len(c.section(points,1.44)),0)
        self.assertEqual(c.t.D["frozen_before_transfer"],["early","late"])

    def test_known_marginal_failure_kept(self):
        r = c.read(c.t.gas("early"),"count",1.44,c.release())
        self.assertAlmostEqual(r["spin"]["radius"],12.352564,places=4)
        self.assertGreater(r["spin"]["marginal"][0],1.)
        self.assertEqual(r["spin"]["marginal"][1],0.)
        self.assertGreater(r["spin"]["square"],0)
        self.assertTrue(r["spin"]["window"])
