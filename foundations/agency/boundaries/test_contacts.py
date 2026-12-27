from unittest import TestCase
from . import contacts as c


class Boundary(TestCase):
    def test_return(self):
        z = c.run(63, 63, 1)
        self.assertEqual(z[0], c.INPUT)
        self.assertEqual(z[3], c.INPUT[::-1])
        self.assertEqual(z[6], c.INPUT)
        self.assertEqual(len(c.infer(z[1])), 1)
        self.assertEqual(len(c.infer(z[3])), 2)
        self.assertEqual(len(c.infer(z[6])), 15)
        self.assertEqual(c.infer(z[1]), c.history(z))

    def test_delayed(self):
        z = c.run(1, 0, 3)
        self.assertEqual(z[2], c.INPUT)
        self.assertEqual(len(c.infer(z[3])), 1)
        self.assertEqual(c.run(63, 63, 3, bridge="twice"), c.run(0, 0, 3))

    def test_reuse(self):
        for kind in ("cell","chain"):
            z = c.run(63, 63, 2, kind=kind)
            self.assertEqual(z, c.run(63, 63, 2, kind=kind, pause=2))
            self.assertNotEqual(z, c.run(63, 63, 2, kind=kind, flip=(2,0,"logical")))
            self.assertEqual(z == c.run(63, 63, 2, kind=kind, flip=(2,0,"first")),
                             kind == "chain")

    def test_copy(self):
        p = c.INPUT[:2]+c.INPUT[:2][::-1]
        a = c.run(63,63,1,initial=p)
        b = c.run(63,63,1,initial=p,bridge="self")
        self.assertEqual(a,b)
        self.assertNotEqual(c.run(63,63,1,initial=p,flip=(1,1,"logical")),
                            c.run(63,63,1,initial=p,flip=(1,1,"logical"),bridge="self"))

    def test_nonlinear_counterexample(self):
        row = list(c.INPUT)
        row[0] ^= row[1] & row[2]
        self.assertEqual(len(c.infer(row)), 15)
        self.assertEqual(len(c.direct(tuple(row))), 2)
