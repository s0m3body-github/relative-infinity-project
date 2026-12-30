import unittest
from . import transmission as t


class Transmission(unittest.TestCase):
    def test_cells(self):
        for name,path,k in t.m.entries():
            rows=t.distributions(path,k,t.m.ZERO)
            for row,goal in zip(rows,t.m.products(path,k,t.m.ZERO)):
                self.assertAlmostEqual(sum(row),1.)
                self.assertGreaterEqual(min(row),-1e-10)
                self.assertAlmostEqual(t.correlate(row,1.,1.),goal)

    def test_separate(self):
        tight=t.solve("X-Z-","W",t.m.ZERO)
        self.assertGreater(tight["both"],1.)
        self.assertIsNone(tight["alice"])
        self.assertLessEqual(tight["both"],tight["bob"] or float("inf"))
        self.assertGreaterEqual(tight["both"]**2,tight["joint"]-1e-10)

    def test_neutral(self):
        self.assertEqual(t.solve("start","S",t.m.ZERO)["both"],1.)

    def test_signed_negative(self):
        for z in ((0.,0.,.005,0.),(0.,0.,0.,-.005)):
            a=t.distributions("X-X-","W",z)
            t.same([t.correlate(row,1.,1.) for row in a],t.m.products("X-X-","W",z))

    def test_large_gain(self):
        z=t.m.SHIFTS[27]
        items=[t.solve(p,k,z)[arm] for name,p,k in t.m.entries() for arm in ("alice","bob")]
        self.assertTrue(any(x is not None and x>1024. for x in items))
