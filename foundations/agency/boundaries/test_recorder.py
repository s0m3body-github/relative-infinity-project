from unittest import TestCase
from . import recorder as r


class Receiver(TestCase):
    def test_ask_after_isolation(self):
        for n in (1,2,3,4,7,8):
            x = tuple(1<<j for j in range(n))
            tape, live = r.collect(x, patterned=True)
            self.assertEqual(len(tape), n)
            self.assertEqual(tape, r.collect(x)[0])
            self.assertEqual(r.read(tape)[0], x)
            self.assertEqual(live==(0,)*n, n in (1,3,7))

    def test_broken(self):
        t,_ = r.collect((1,2,4,8))
        self.assertNotEqual(r.read(t[::-1])[0], (1,2,4,8))
        self.assertNotEqual(r.read(t, broken=1)[0], (1,2,4,8))
        self.assertEqual(r.read(t)[1], t)
