import unittest
from .identity_study import separation, partition


class Counterpart(unittest.TestCase):
    def test_partition(self):
        # Distinguishability by one selected component only.
        r={"early":[0.,1.,2.,3.],"late":[0.,1.,2.,3.]}
        q=dict(r,late=[.2,1.,2.,3.])
        self.assertEqual(separation(r,q),0.)
        q=dict(r,late=[0.,1.001,2.,3.])
        self.assertGreater(separation(r,q),1e-5)
        self.assertEqual(partition([r,r,q,q]),[[0,1],[2,3]])
        self.assertEqual(partition([r,q,r,q]),[[0,2],[1,3]])
        self.assertEqual(partition([r,q,r,q], [r,q,r,q]),[[0,1,2,3]])
