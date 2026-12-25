from unittest import TestCase
import numpy as np
from . import resupply as r
from . import reuse_world as w


class RelayTest(TestCase):
    def test_incoming_budget(self):
        for n in (0,1,9,18):
            case = r.configure("loop-"+str(n))
            state,log = r.scene(case)
            self.assertEqual(len(log["reads"]),16)
            self.assertAlmostEqual(sum(abs(state[3][s,3])**2 for s,_,_ in log["reads"]),2.)
            self.assertEqual(len(log["clears"]),15)
            self.assertTrue(np.all(np.diff(log["times"])>0))
            self.assertEqual(state[0][-1],18.)
            self.assertEqual(state[3][-1,3],0.)

    def test_old_graph(self):
        for name in r.RETRY:
            s,a = r.scene(r.configure(name))
            t,b = w.scene(w.config(name))
            for u,v in zip(s,t):
                np.testing.assert_array_equal(u,v)
            self.assertEqual([x-y for x,y in zip(a["times"],b["times"])].count(-1),len(b["kicks"]))

    def test_predicted_action(self):
        data = r.expected(r.configure("loop-0"))
        self.assertEqual([j["move"] for j in data["reads"]],[1]*12+[0]*4)
        self.assertAlmostEqual(sum(j["action"]+j["out"]**2 for j in data["reads"])+
                               data["reads"][-1]["held"]**2,2.,10)

    def test_colliding(self):
        x,y = (r.expected(r.configure("equal-"+str(n))) for n in (0,1))
        self.assertAlmostEqual(x["d"],y["d"],10)
