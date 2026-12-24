"""Check the model at the source, on both wings and on joint records."""
import math
import unittest


class Link(unittest.TestCase):
    def test_orders_and_direction(self):
        from .link import apply, turn, pair, product, contrast
        a,b = turn(.37,64),turn(-1.38,64)
        self.assertEqual(apply(a,pair(5,2),b),apply(a,pair(5,2),b,reverse=True))
        self.assertEqual(product(a, turn(-.37,64))[1:3], (0,0))
        for theta in (0., .7, -2.):
            self.assertAlmostEqual(contrast(.2,theta,True,0,2),-math.cos(.2-theta))
            self.assertAlmostEqual(contrast(.2,theta,False,0,2),math.cos(.2-theta))

    def test_partial_source_and_roundoff(self):
        from .link import weights, allocate, turn, pair, apply
        k = pair(3,1)
        for power in (1,2,3,4):
            w = [weights(apply(turn(.41,16),k,turn(b,16)),power) for b in (0.,.72,1.81)]
            unchanged = all(sum(v[:2])*sum(w[0])==sum(w[0][:2])*sum(v) for v in w)
            self.assertEqual(unchanged,power==2)
            for m in (1,2,3,7,256):
                for v in w:
                    for guard in (True,False):
                        q = allocate(v,m,guard)
                        self.assertEqual(sum(q),m)
                        self.assertGreaterEqual(min(q),0)
                if power == 2:
                    self.assertEqual(len({sum(allocate(v,m,True)[:2]) for v in w}),1)

    def test_reference_and_control(self):
        from .link import chain, delft, contrast
        for n in (2,3,6,8,15):
            for anti in (True,False):
                self.assertAlmostEqual(chain(n,anti,0,2),n*(1-math.cos(math.pi/(2*n))))
                self.assertAlmostEqual(chain(n,anti,0,0),1.)
        for herald in (0,1):
            self.assertAlmostEqual(sum(delft(herald,0,2)),2*math.sqrt(2))
            self.assertAlmostEqual(sum(delft(herald,0,0)),2.)
        # Orthogonal analyzers give zero for an ideal pair, all powers.
        for p in (1,2,3,4):
            self.assertAlmostEqual(contrast(math.pi/2,0.,False,32,p),0.)
