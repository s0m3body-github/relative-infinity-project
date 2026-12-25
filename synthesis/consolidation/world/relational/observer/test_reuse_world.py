"""Protocol controls on the physical assembly and its external checks."""
from unittest import TestCase
import numpy as np
from . import reuse_world as w


class AssemblyTest(TestCase):
    def test_strictly_increasing_audit_times(self):
        for part in w.PARTS[1:]:
            _,log = w.scene(w.config(part))
            self.assertTrue(np.all(np.diff(log["times"])>0),part)

    def test_supply(self):
        for part,count,clears in (("read-0",6,0),("perfect-9",6,5),("dark-1",2,0)):
            case = w.config(part)
            state, log = w.scene(case)
            x,p,m,z,edges = state
            self.assertEqual(len(x),24+3*count+clears)
            self.assertEqual(len(log["reads"]),count)
            self.assertEqual(len(log["clears"]),clears)
            self.assertEqual(len(edges),len(x)-1)
            self.assertEqual(z[w.R,3],0.)

    def test_installation(self):
        state,log = w.scene(w.config("right-4"))
        self.assertEqual(len(log["kicks"]),8)
        self.assertEqual(len(state[0]),24+3*8+3*2+1)
        self.assertEqual(state[3][log["kicks"][0][0],3],.001j)
        self.assertEqual(state[3][log["kicks"][1][0],3],-.001j)

    def test_no_programmed_outcome(self):
        a,b = (w.scene(w.config(f"read-{i}"))[0] for i in (0,9))
        for j in (0,1,2,4):
            np.testing.assert_array_equal(a[j],b[j])
        np.testing.assert_array_equal(a[3][:6],b[3][:6])

    def test_same_position(self):
        a,b = (w.reference(w.config(f"same-{n}")) for n in (9,10))
        self.assertAlmostEqual(a["d"],b["d"],13)

    def test_false_positive(self):
        for part,want in (("read-9",[0,1,1]),("recover-9",[0,1,0]),
                          ("perfect-0",[1,1,1]),("right-4",[1,1]),("flip-9",[0,1])):
            out = w.reference(w.config(part))
            self.assertEqual([s["move"] for s in out["reads"]][:len(want)],want)
