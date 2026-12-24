import unittest

import numpy as np


class Paths(unittest.TestCase):
    def test_histories(self):
        from . import edge as e
        counts = e.paths()
        self.assertEqual(len(counts),2048)
        self.assertEqual(sum(r[0]==5 for r in counts),2)
        self.assertEqual(sum(r[0]==-5 for r in counts),2)
        self.assertEqual(max(abs(r[0]) for r in counts),5)
        for k in (-5,5):
            self.assertEqual(len(set(r[1] for r in counts if r[0]==k)),1)
        self.assertEqual(e.bound()["single"],1/512)

    def test_independent_table_and_paths(self):
        from . import edge as e
        from .mixture import response
        phi = np.array([0.,.21,.789,1.27,np.pi/2,2.4])
        rows = response(phi,0.,0.,"long")
        np.testing.assert_allclose(rows["1E"],e.table(phi),atol=2e-13)
        np.testing.assert_allclose(rows["4B"],e.interfere(phi),atol=2e-13)
        self.assertAlmostEqual(rows["4B"][4,-2],1/512)
        self.assertAlmostEqual(rows["4B"][4,1],1/512)

    def test_observer(self):
        from . import edge as e
        np.testing.assert_array_equal(e.detector(7,0.,0.),np.eye(7))
        k = e.detector(13,.149,0.)
        np.testing.assert_allclose(k,k.T)
        self.assertLess(k[0].sum(),1.)
        self.assertAlmostEqual(k[6].sum(),1.)
        a = e.detector(13,.149,.04)
        self.assertGreater(a[6,7],a[6,5])
        self.assertTrue(np.all(a.sum(axis=1)<=1.+1e-14))
        self.assertLess(e.bound()["single"],e.bound()["minimum"])
