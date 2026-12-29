from unittest import TestCase
from .audit import binary32, heldout, linkage
from .screen import common, evaluate_pair


class Inspection(TestCase):
    def test_exact_floats(self):
        self.assertEqual(binary32(0),0)
        self.assertEqual(binary32(0x80000001),-1)
        self.assertEqual(binary32(0x3f800000),1<<149)
        with self.assertRaises(ValueError):
            binary32(0x7f800000)

    def test_lost_control(self):
        archive = {"sed1","sed2","sed21","sed22"}
        usable = {"sed1":1, "sed21":1, "sed22":3}
        self.assertEqual(linkage(archive,usable,2), {"sed1":1,"sed2":3})
        self.assertEqual(linkage(archive,usable,1), {})
        self.assertEqual(linkage(set(usable),usable,2), {})

    def test_independent_scoring(self):
        x,y = common()
        row = evaluate_pair(x,y)
        self.assertAlmostEqual(heldout(x,y,0),row["pf"],places=12)
        self.assertAlmostEqual(heldout(y,x,0)-heldout(y,x,1),row["adjusted_fp"],places=12)
