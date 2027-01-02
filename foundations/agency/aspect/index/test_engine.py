"""Checks of the shared module engine and of the three studies built on it, on reduced sizes."""
from math import sqrt
import unittest
import numpy as np
from foundations.agency.aspect.index import engine,wired,silence,subjects


class EngineTest(unittest.TestCase):
    def test_links_in_pattern_space_match_explicit_matrices(self):
        rng = np.random.default_rng(5)
        edges = [(0,1,.3),(1,0,.2),(2,0,.7),(2,1,.1),(4,3,.5),(0,4,.25)]
        net = engine.Net(5,edges,rng,units=32,stored=4)
        x = rng.choice((-1.,1.),size=(3,5,32)).astype(np.float32)
        h = np.matmul(x.transpose(1,0,2),net.inside_t).transpose(1,0,2).copy()
        for (t,s,w),order in zip(sorted(edges),net.order):
            M = w*engine.SHARE*net.scale*(net.xi[t].T@net.xi[s][order])
            h[:,t] += x[:,s]@M.T
        self.assertLess(float(np.abs(h-net.field(x)).max()),1e-4)
        self.assertAlmostEqual(net.scale,sqrt(32/4)/32)

    def test_closed_paths_and_predicted_set(self):
        # 0 -> 1 -> 2 -> 1, 2 -> 3, 4 -> 0, 5 alone, 6 -> 6
        pairs = [(1,0),(2,1),(1,2),(3,2),(0,4),(6,6)]
        drives,closed = engine.on_closed_path(7,pairs)
        self.assertEqual(closed.tolist(),[False,True,True,False,False,False,True])
        reach,loop = engine.predicted(drives,closed,0)
        self.assertEqual((sorted(reach),sorted(loop)),([1,2,3],[1,2,3]))
        self.assertEqual(engine.predicted(drives,closed,3),(set(),set()))
        ring = engine.on_closed_path(500,[((a+1)%500,a) for a in range(500)])[1]
        self.assertTrue(ring.all())
        self.assertFalse(engine.on_closed_path(500,[(a+1,a) for a in range(499)])[1].any())

    def test_phrase_count(self):
        self.assertEqual(engine.phrases(bytes([0,0,0,1,1,0,1,0,0,1,0,0,0,1,0,1])),6)
        self.assertEqual(engine.phrases(bytes(64)),2)

    def test_variants_of_a_diagram(self):
        count,links,kinds = wired.diagram("macaque47")
        self.assertEqual((count,len(links),len(kinds)),(47,505,47))
        rng = np.random.default_rng(1)
        shuffled = wired.variant(count,links,"shuffled",rng)
        sent = lambda l:sorted((s,w) for t,s,w in l)
        got = lambda l:np.bincount([t for t,s,w in l],minlength=count).tolist()
        self.assertEqual((sent(shuffled),got(shuffled)),(sent(links),got(links)))
        self.assertEqual(len(set((t,s) for t,s,w in shuffled)),505)
        self.assertNotEqual(sorted(shuffled),sorted(links))
        forward = wired.variant(count,links,"forward",rng)
        self.assertFalse(engine.on_closed_path(count,[(t,s) for t,s,w in forward])[1].any())
        self.assertGreater(len(forward),100)
        for d in wired.DIAGRAMS:
            n,l,k = wired.diagram(d)
            self.assertTrue(all(0<=t<n and 0<=s<n and t!=s and w>0 for t,s,w in l))

    def test_reduced_runs(self):
        wired.BURN,wired.AFTER = 32,96
        row = wired.run("macaque47:real:0.3:1")
        self.assertEqual(len(row["trials"]),48)
        self.assertEqual(max(x["units_unreachable"] for x in row["trials"]),0.)
        self.assertTrue(all(x["held"]==0 for x in row["trials"] if x["drives"]==0))
        silence.BURN,silence.AFTER,silence.PULSED = 32,96,48
        for part in ("chain:awake:1","pairs:sedated:1"):
            out = silence.run(part)
            self.assertTrue(0<=out["pulse_complexity"] and 0<=out["held"]<=16)
        subjects.BURN,subjects.AFTER = 32,(16,96)
        out = subjects.run("two_0.0:1")
        self.assertEqual(max(max(out[k]["rest_units"]) for k in subjects.RESETS),0.)
        self.assertEqual(out["loop"]["loop_units"][-1],0.)
        self.assertGreater(out["none"]["loop_units"][0],0.)
        out = subjects.run("copies_8:1")
        self.assertTrue(out["loop_same_without_and_with_rest_reset"])
        self.assertEqual(out["rest"]["rest_units"][0]>0,True)


if __name__=="__main__":
    unittest.main()
