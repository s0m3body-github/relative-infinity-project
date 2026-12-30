import unittest
from . import odds as o


class Testing(unittest.TestCase):
    def test_leak(self):
        r=o.attack()
        self.assertEqual(r["fair"],.5)
        self.assertEqual(r["early"],0.)
        self.assertEqual(r["late"],4.)

    def test_risk(self):
        self.assertIsNone(o.target(.8,.79,1/3))
        r=o.target(.7,.74,2/3)
        self.assertLessEqual(r["miss"],1/30)
        self.assertGreater(o.miss(.7,.74,2/3,r["n"]-1),1/30)
        self.assertEqual(o.log_factor(.7,.74,None),0.)
        self.assertLess(o.log_factor(.7,.74,.7),0.)

    def test_arm(self):
        base=o.case("primary","4",1.,0.,0.)
        self.assertTrue(base["budget"])
        self.assertIsNone(o.case("joint","1",1.,0.,0.)["budget"])
        self.assertIsNone(o.case("primary","4",1.,.5,0.)["budget"])
        self.assertIsNone(o.case("primary","4",1.,0.,.01)["budget"])
        self.assertGreater(o.case("primary","4",1.,0.,.001)["budget"],base["budget"])
