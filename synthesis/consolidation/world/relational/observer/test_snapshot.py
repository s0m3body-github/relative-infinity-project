import unittest

from . import snapshot as s


class Snapshot(unittest.TestCase):
    def test_device(self):
        self.assertEqual(len(s.W),353)
        self.assertEqual(s.actual(173),s.G[172]-s.RHO)
        self.assertEqual(s.actual(174),s.G[173]+s.RHO)
        self.assertEqual(s.actual(172),s.G[171])

    def test_future(self):
        self.assertEqual([s.words(i) for i in range(172,175)],[[1,1],[0,1],[0,0]])

    def test_confounding(self):
        self.assertLess(s.pair(174)["worst"],s.Z//5)
        self.assertLess(s.survey(),s.Z//5)

    def test_late(self):
        self.assertEqual(s.merged(173,14),[1,1,1])
        self.assertEqual(s.merged(174,14),[0,0,0])
