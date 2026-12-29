from unittest import TestCase
from .units import convert,decide


class Meaning(TestCase):
    def test_scale(self):
        for x in (0.,.002,.009):
            f,affected = convert(x,True)
            self.assertTrue(affected)
            self.assertAlmostEqual(f,.028)
            self.assertAlmostEqual(f,convert(x,False)[0]/50)
        for x in (.01,1.,2.):
            self.assertEqual(convert(x,True),convert(x,False))
            self.assertAlmostEqual(convert(x,True)[0],1.4/4000)

    def test_artifact(self):
        block = [[]]*25+[[6000]*47]
        self.assertEqual(decide(block,True), (25,0,0))
        self.assertEqual(decide(block,False), (26,0,1))
        self.assertEqual(decide([[1500,4499,4500,5500,8499,8500]],False),(1,1,1))
