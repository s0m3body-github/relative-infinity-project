"""An unread local record can hurt while revealing nothing."""
from unittest import TestCase
from . import dependence as d


class Dependence(TestCase):
    def test_hidden(self):
        r = d.locate(1)
        self.assertEqual(r["full"], "123")
        self.assertEqual(r["visible"], "")
        self.assertEqual(r["sensitive"], "123")
        self.assertAlmostEqual(r["subsets"]["012"]["trace"], 0.)
        self.assertAlmostEqual(r["subsets"]["123"]["trace"], .75)

    def test_moving(self):
        for lap, site in ((0, "0"), (11, "1"), (12, "0")):
            r = d.locate(lap)
            self.assertEqual(r["full"], site)
            self.assertEqual(r["sensitive"], site)
            self.assertEqual(r["visible"], site)

    def test_copy(self):
        x = d.locate(1)["changes"][1]
        self.assertAlmostEqual(x["X"]["read"], 1.)
        self.assertAlmostEqual(x["X"]["overlap"], .5)
        self.assertAlmostEqual(x["blank"]["overlap"], .25)

    def test_noise(self):
        self.assertLess(d.loss(.01)["error"], 1e-10)
