from unittest import TestCase
from . import game


class Game(TestCase):
    def test_limit(self):
        for d in (0,1,5,6,13,14):
            row = game.trial(d,"single")
            self.assertFalse(row["flags"])
            self.assertEqual(row["win"]>.75,d<=5)
            self.assertEqual(row["witness"]>1,d<=13)

    def test_echo(self):
        self.assertAlmostEqual(game.trial(4,"echo")["win"],.5+2**-.5/2)
        for channel in ("copy","fresh","renewal","logged"):
            self.assertAlmostEqual(game.trial(4,channel)["win"],.5)
