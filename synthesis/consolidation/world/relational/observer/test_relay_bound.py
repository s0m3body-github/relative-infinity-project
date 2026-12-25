from unittest import TestCase
from . import relay_bound as bound


class RotationTest(TestCase):
    def test_idle(self):
        r = bound.enclose(9,16)
        self.assertEqual(r["a"],[0,0])
        self.assertEqual(r["b"],[bound.U,bound.U])

    def test_kicks(self):
        x,y,cost = bound.rotate(bound.U,0,(0,0))
        self.assertEqual((x,y),(bound.U,0))
        self.assertGreaterEqual(cost,0)

    def test_margin(self):
        action = bound.enclose(0,1024)
        self.assertGreater(action["actions"][0][0]*24,bound.U)
        self.assertLess(action["actions"][-1][1]*24,bound.U)
