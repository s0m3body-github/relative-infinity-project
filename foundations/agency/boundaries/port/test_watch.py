from itertools import product
from unittest import TestCase
from . import wire, watch


class Decision(TestCase):
    def test_deadline(self):
        for s in range(4,202,2):
            k = (s//2).bit_length()-1
            for r in (4,16,64):
                m = watch.wait(s,r)
                self.assertLess(4**m,5*r*(1<<k)*k*(k+1))
                self.assertGreaterEqual(4**(m+1),5*r*(1<<k)*k*(k+1))

    def test_quiet(self):
        for kind,n in product(("arms","through"),(4,6,16)):
            pilots = [(1,0)]+[(0,1),(1,1)]*14
            word = wire.circuit(wire.World(kind,n,1),pilots)
            self.assertEqual(watch.listen(word,pilots,16),(kind,n,n+watch.wait(n,16)))
            self.assertIsNone(watch.listen(word[:n],pilots[:n],16))

    def test_hidden(self):
        for kind in ("arms","through"):
            word = [(1,1),(0,1),(0,1),(1,0),(1,0),(1,1)]
            w = watch.prepare(kind,word)
            self.assertEqual(wire.circuit(w,[(1,0)]*6),word)

    def test_survival(self):
        for n in (4,6,8):
            for delay in (0,1,2):
                counts = watch.surviving(n,lambda _:delay)[n]
                for kind in ("arms","through"):
                    self.assertEqual(counts[kind],watch.direct(kind,n,lambda _:delay))

    def test_private(self):
        for kind in ("arms","through"):
            row = watch.private(kind,12,16,4)
            self.assertGreater(row["errors"],0)
            self.assertGreaterEqual(row["earlier"],2)
            self.assertFalse(row["flags"])
        self.assertEqual(watch.roster(16)["wrong"],16)
