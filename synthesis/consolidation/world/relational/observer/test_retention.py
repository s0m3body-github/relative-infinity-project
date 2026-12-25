import unittest

from . import retention as r


class Summit(unittest.TestCase):
    def test_free(self):
        x,v,peak = r.encounter(0.,512)
        self.assertEqual((x,v,peak),(0.,0.,0.))

    def test_critical(self):
        with self.assertRaises(ValueError):
            r.encounter(.25,2048)

    def test_pass_and_turn(self):
        for height,answer in ((.22,0.),(.27,1.)):
            x,v,peak = r.encounter(height,2048)
            self.assertLess(peak,1.e-6)
            self.assertAlmostEqual(v,answer,places=6)
            self.assertEqual(x>8,answer==1.)
