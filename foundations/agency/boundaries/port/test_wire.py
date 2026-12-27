from unittest import TestCase
from . import wire as w


class Wire(TestCase):
    def test_isolated_columns(self):
        from .wire_study import adaptive
        # A change in one packed trial must not drive another one.
        for kind in ("arms","through"):
            for b in (0,1):
                seed = w.basis(kind,8)
                trials = 2*len(seed[0])
                packed = adaptive(w.World(kind,8,b,seed),23,(1<<trials)-1)
                for j in range(trials):
                    one = tuple(tuple((z>>j)&1 for z in layer) for layer in seed)
                    solo = adaptive(w.World(kind,8,b,one),23,1)
                    sliced = [tuple((z>>j)&1 for z in row) for row in packed]
                    self.assertEqual(solo,sliced)

    def test_first_signal(self):
        for n in (4,6,10):
            for memory in (0,1):
                a = w.trace(w.World("arms",n,memory),[(1,0)]+[(0,0)]*(2*n))
                b = w.trace(w.World("through",n,memory),[(1,0)]+[(0,0)]*(2*n))
                self.assertEqual(a[:n],b[:n])
                self.assertEqual(w.plus(a[n],b[n]),(1,1))
                self.assertEqual(list(map(w.pool,a)),list(map(w.pool,b)))

    def test_matched_port(self):
        for kind,index in (("arms",0),("through",1)):
            for n in (4,6):
                world = w.World(kind,n,1)
                pilot = [(1,0),(0,1),(1,1)]+[(0,0)]*16
                baseline = w.circuit(world,pilot)
                self.assertTrue(all(v==(0,0) for v in baseline[:n]))
                self.assertEqual([x[index] for x in baseline[n:]],[x[0] for x in pilot[:-n]])

    def test_sink(self):
        sink = w.World("sink",8,1)
        self.assertEqual(w.trace(sink,[(1,0)]*11),[(0,0)]*11)
        self.assertTrue(sink.changed)
        with self.assertRaises(ValueError):
            w.World("arms",5,0)

    def test_inverse(self):
        for kind in ("arms","through"):
            world = w.World(kind,8,1)
            saved = world.layers()
            for u in [(1,1),(0,1),(1,0)]:
                world.step(u)
            for u in [(1,0),(0,1),(1,1)]:
                world.step(u,backwards=True)
            self.assertEqual(world.layers(),saved)
