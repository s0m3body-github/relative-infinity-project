import unittest
from . import ppm


class Calibration(unittest.TestCase):
    def test_move(self):
        for i,pair in enumerate(("10","00","00","00","01")):
            for n,y in zip((91,108),pair):
                self.assertEqual(ppm.expected(i,n),int(y))

    def test_common_weights(self):
        bank = {i:dict(weights=b,rms=.02) for i,b in
                ((0,[.1,.4]),(-1,[.3,.5]),(1,[.2,.36]),(2,[.41,.7]),(-2,[.1,.8]))}
        self.assertEqual(ppm.intersection(bank,1)["range"],[.3,.36])
        self.assertIsNone(ppm.intersection(bank,2)["range"])
        bank[1]["rms"] = .05
        self.assertIsNone(ppm.intersection(bank,1)["range"])
