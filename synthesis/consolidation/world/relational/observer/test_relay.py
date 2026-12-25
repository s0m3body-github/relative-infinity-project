from unittest import TestCase
from . import relay


class PredictionTest(TestCase):
    def test_supply(self):
        for n in (0,1,9,18):
            r = relay.predict(n)
            self.assertLess(r["balance"],1.e-9)
        self.assertIsNone(relay.predict(9)["first_miss"])
        self.assertLessEqual(relay.predict(0)["first_miss"],16)

    def test_disturbance(self):
        z = relay.match()
        self.assertTrue(0<z["seed"]<.001)
        self.assertAlmostEqual(z["positions"][0],z["positions"][1],places=10)
