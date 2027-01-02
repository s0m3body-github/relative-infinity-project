"""Reduced runs of the redundant study."""
import unittest
import numpy as np
from foundations.agency.aspect.index import redundant,engine


class RedundantTest(unittest.TestCase):
    def test_counterpart_links_pair_like_with_like(self):
        # Random patterns of few units overlap, so the check uses many units and asks for the largest projection.
        net = engine.Net(4,[(0,2,1.),(2,0,1.),(1,0,.3),(3,2,.3)],np.random.default_rng(0),units=1024,stored=4)
        net.order[np.abs(net.target-net.source)==2] = np.arange(4)
        x = np.zeros((1,4,1024),np.float32)
        x[0,2] = net.xi[2,1]
        h = net.field(x)[0,0]-np.matmul(x.transpose(1,0,2),net.inside_t).transpose(1,0,2)[0,0]
        onto = np.abs(net.xi[0]@h)
        self.assertEqual(int(onto.argmax()),1)
        self.assertGreater(float(onto[1]),3*float(np.delete(onto,1).max()))

    def test_reduced_runs(self):
        redundant.BURN,redundant.AFTER,redundant.LAGS = 32,64,(16,64)
        out = redundant.run("1.0:1.0:1")
        self.assertEqual(len(out["silencing"]["one"]["agreement"]),2)
        self.assertTrue(0<=out["counterparts_same"]<=1)
        out = redundant.run("0.0:0.0:1")
        self.assertTrue(0<=out["kept_first_ring"]<=8)


if __name__=="__main__":
    unittest.main()
