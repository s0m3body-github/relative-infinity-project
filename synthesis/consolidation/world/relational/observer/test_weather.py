"""Directional contamination of a position, through existing exchange alone."""
from unittest import TestCase
from . import weather as w


class WeatherTest(TestCase):
    def test_seed(self):
        z = w.seed(0)
        self.assertAlmostEqual(z["pair"],.00729454,7)
        self.assertAlmostEqual(z["m"],.15994379,7)

    def test_polarity(self):
        self.assertEqual(w.kicks("left",1),[(-1,1j),(-1,-1j)])
        self.assertEqual(w.kicks("mirror",1),w.kicks("right",1)+w.kicks("left",1))

    def test_target(self):
        self.assertEqual([w.trial("right",n)["moving"] for n in (0,1,4,5)],
                         [False,False,True,True])

    def test_counteraction(self):
        self.assertAlmostEqual(w.trial("mirror",3)["d"],w.trial("real",4)["d"],12)
