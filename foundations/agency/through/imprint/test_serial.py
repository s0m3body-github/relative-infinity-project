from unittest import TestCase
from math import cos,pi
from .serial import coherent,walk,fidelity,layers,iterate,permute


class Serial(TestCase):
    def test_strict_separation(self):
        for n in (1,3,5,7):
            a = layers(n)
            target = cos(pi/(2*(n+1)))**(n+1)
            self.assertAlmostEqual(fidelity(a),target)
            self.assertAlmostEqual(coherent(a),target)
            self.assertAlmostEqual(walk(a)["joint"],target)
            self.assertAlmostEqual(iterate(a,1.)[0],target)
            if n>1:
                self.assertGreater(target,.5)
                self.assertGreater(walk(a)["defect"],0.)

    def test_order(self):
        self.assertGreater(permute(5)["failures"],0)
        self.assertAlmostEqual(walk(layers(5))["failure"],0.)

    def test_dephasing(self):
        a = layers(3)
        self.assertAlmostEqual(iterate(a,1.)[1],0.)
        self.assertGreater(iterate(a,0.)[1],0.)
