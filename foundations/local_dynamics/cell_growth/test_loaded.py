"""An equipotential ring and a local source provide exact transport controls."""
import unittest
import numpy as np
from . import mesh,loaded

class LoadedTests(unittest.TestCase):
    def test_return(self):
        a=mesh.torus(16,1)
        p=loaded.loops(a,11,avoid=True,steps=8,draws=500)
        self.assertEqual(p["histogram"],{"8":500})
        r=loaded.loops(a,11,avoid=False,steps=8,draws=500)
        self.assertLess(r["mean"],8)
        self.assertGreaterEqual(r["mean"],1)

    def test_green(self):
        a=mesh.torus(32,1)
        r=loaded.source(a,0)
        self.assertLess(r["error"],1e-8)
        self.assertAlmostEqual(r["profile"][1],1-1/r["cut"],10)
        self.assertAlmostEqual(r["charge"],2/r["cut"],10)

    def test_equal_patch(self):
        a=mesh.torus(12,2)
        u=np.full(a.shape[0],.4)
        links=loaded.endpoints(a)
        for k in (1,4,64):
            p=loaded.transport(a,links,u,64,{str(k):1},"pair")
            f=((1-.4/128)/(1+.4/128))**64
            T=(1-(.4/128)**2)**k
            self.assertLess(p["max_log_private"],0.)
            self.assertAlmostEqual(p["cost"][0],T/(f*f),10)
            self.assertLess(p["mismatch"],1e-11)

    def test_zero_endpoint(self):
        a=mesh.torus(24,1)
        u=np.zeros(24)
        u[0]=.5
        links=loaded.endpoints(a)
        pair=loaded.transport(a,links,u,1,{"1":1},"pair")
        avg=loaded.transport(a,links,u,1,{"1":1},"mean")
        self.assertEqual(pair["impossible"],0)
        self.assertEqual(avg["impossible"],2)

    def test_clocks(self):
        a=mesh.torus(24,1)
        u=np.full(24,.2)
        x=loaded.screen(a,loaded.endpoints(a),u,1,{"1":1},"pair",[0,9])
        self.assertAlmostEqual(x["loaded_hops"],9*(1+.1)**3/(1-.1),10)
        self.assertAlmostEqual(x["observer_round_trip"],2*x["loaded_hops"]*9/11,9)
