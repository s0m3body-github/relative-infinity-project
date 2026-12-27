"""An autonomous finite register must retain blocked branches, too."""
from unittest import TestCase
from . import store as s


class Store(TestCase):
    def test_dimension(self):
        for n in range(1, 8):
            self.assertEqual(s.size(n, 1), 1+7*n)
            self.assertEqual(s.size(n, n), 8**n)
            for k in range(n+1):
                for i in (0, s.size(n, k)//2, s.size(n, k)-1):
                    self.assertEqual(s.pack(s.unpack(i, n, k), n), i)

    def test_dirty(self):
        state, check = s.step(0, 5, 3, 1)
        self.assertEqual(check, 0)
        old = state
        state, check = s.step(state, 2, 3, 1)
        self.assertEqual(check, 2)
        self.assertEqual(s.step(state, check, 3, 1, inverse=True), (old, 2))

    def test_wrap(self):
        state = 0
        for symbol in (4, 0, 0):
            state, check = s.step(state, symbol, 3, 3)
            self.assertEqual(check, 0)
        self.assertEqual(s.step(state, 0, 3, 3), (0, 4))

    def test_joint(self):
        for r in (0., .001, .2):
            a, b, c, d, den = s.joint(r)
            self.assertEqual(a+b+c+d, den)
            self.assertAlmostEqual((c+d)/den, 7*(1-(1-2*r)**4)/8)
            self.assertEqual(s.prefix(1, 1, (a, b, c, d)), [a-b, a-b+c-d])
