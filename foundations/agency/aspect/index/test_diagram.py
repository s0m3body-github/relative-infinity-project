"""Checks of the calculations on wiring diagrams and of the worm with its links turned."""
import unittest
import numpy as np
from foundations.agency.aspect.index import thinning,turned,wired,joining


class DiagramTest(unittest.TestCase):
    def test_components_and_paths(self):
        # 0 -> 1 -> 2 -> 0, 2 -> 3 -> 4 -> 3, 5 alone
        links = [(1,0),(2,1),(0,2),(3,2),(4,3),(3,4)]
        drives = [[] for _ in range(6)]
        for t,s in links:
            drives[s].append(t)
        label = thinning.components(6,drives)
        self.assertEqual(len(set(label[:3])),1)
        self.assertEqual(label[3],label[4])
        self.assertEqual(len(set(label.tolist())),3)
        self.assertEqual(thinning.shortest_closed_path(6,links).tolist(),[3,3,3,2,2,0])
        closed,largest,kept = thinning.read(6,links,np.random.default_rng(0))
        self.assertAlmostEqual(closed,5/6)
        self.assertAlmostEqual(largest,.5)
        ring = [((a+1)%300,a) for a in range(300)]
        self.assertEqual(thinning.read(300,ring,np.random.default_rng(0)),(1.,1.,1.))
        self.assertEqual(thinning.read(300,ring[:-1],np.random.default_rng(0)),(0.,0.,0.))

    def test_turned_worm(self):
        count,links,kinds = wired.diagram("worm_turned")
        back = wired.diagram("worm")[1]
        self.assertEqual(sorted((s,t,w) for t,s,w in links),sorted(back))
        got = {kinds[t] for t,s,w in links}
        sent = {kinds[s] for t,s,w in links}
        self.assertIn("BODYWALL MUSCLES",got)
        self.assertNotIn("BODYWALL MUSCLES",sent)

    def test_reduced_runs(self):
        thinning.DRAWS,thinning.SURVIVE = 2,(1.,.1)
        row = thinning.run("macaque47:real:1")
        self.assertEqual(row["curve"]["1.0"]["on_closed_path"],1.)
        self.assertLess(row["curve"]["0.1"]["links_surviving"],.11)
        self.assertGreater(row["shortest_closed_path"]["share_of_nodes"]["2"],.5)
        row = thinning.run("worm_turned:shuffled:1")
        self.assertEqual(row["nodes"],453)
        joining.BURN,joining.AFTER = 32,64
        out = joining.run("0.001:64:1")
        self.assertEqual(len(out["crossed"]),48)
        self.assertTrue(all(u==0 for c,u in zip(out["crossed"],out["units_after_reset"]) if not c))


if __name__=="__main__":
    unittest.main()
