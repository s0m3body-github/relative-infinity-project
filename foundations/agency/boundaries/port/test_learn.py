from unittest import TestCase
from . import learn as l, wire as w


class Learn(TestCase):
    def test_without_bound(self):
        for kind,bit in (("arms",0),("through",1)):
            m = l.Latch()
            for tick in range(13):
                m.observe((int(tick==7 and bit==0),int(tick==7 and bit==1)))
            for q in (0,1):
                self.assertEqual(m.answer(q),bit^q)

    def test_false_prefix(self):
        z = [(1,0),(1,1),(0,0),(0,1),(1,0)]
        for kind in ("arms","through"):
            t = w.circuit(l.longer(kind,z),[(1,0)]+[(0,0)]*16)
            self.assertEqual(t[:len(z)],z)

    def test_unknown_world(self):
        for k,b in (("arms",0),("through",1)):
            world = w.World(k,6,1)
            rows = l.act(world,10)
            self.assertEqual(rows["choice"],b)
            self.assertEqual(rows["delivered"],(0,1))
