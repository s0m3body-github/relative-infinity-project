from itertools import product
from math import comb, log2
from unittest import TestCase

from .returns import channel, masks, direct, truth, compare, history


class OpenMask(TestCase):
    def test_entropy_is_joint(self):
        for n in range(1, 6):
            copy = [tuple([w & 1]*6) for w in range(1 << n)]
            fresh = list(range(1 << n))
            parity = [w.bit_count() % 2 for w in fresh]
            for k in range(n+1):
                for f, target in [(fresh, k), (copy, k/n), (parity, int(k>0))]:
                    self.assertAlmostEqual(direct(f, k), target)

    def test_extremes_and_interior(self):
        self.assertEqual(compare(truth(4, 0xaaaa))[:2], (True, False))
        self.assertEqual(compare(truth(4, 0x6996))[:2], (False, True))
        self.assertEqual(compare(truth(4, 0xffff))[:2], (True, True))
        for code in (0x1234, 0x6bb2, 0xfffe):
            z = truth(4, code)
            a, b, values = compare(z)
            self.assertFalse(a or b)
            for k, (num, den) in enumerate(values):
                self.assertAlmostEqual(log2(num/den)/(16*comb(4,k)), direct(z, k))

    def test_missing_independence(self):
        # One bit copied twice, either stored coordinate reveals it.
        self.assertEqual(channel([0,1], [0,3], 1), 0)
        # Disjoint open flags on independent bits, XOR always has one unseen input.
        self.assertEqual(direct([0,1,1,0], 1), 1)
        self.assertEqual(list(masks(2, 1)), [1,2])


class PhysicalReturn(TestCase):
    def test_only_local_history(self):
        f = truth(2, 6)
        for route in ("loop", "wire", "replay", "blocked", "unused"):
            for distance, word, replay, flip in product((1,3), range(4), range(4), (0,1)):
                h = history(distance, route, f, word, replay, flip)
                self.assertEqual(len(h), 2*distance+2)
                self.assertEqual(h[:-2], [(None, 0)]*(2*distance))
                reply = {"loop":f[word]^flip, "wire":f[word], "replay":f[replay],
                         "blocked":0, "unused":f[word]^flip}[route]
                self.assertEqual(h[-2:], [(reply,0),(reply,reply if route!="unused" else 0)])
