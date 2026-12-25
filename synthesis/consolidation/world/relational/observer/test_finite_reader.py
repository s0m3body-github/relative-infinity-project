from unittest import TestCase
from . import finite_reader as f


class Finite(TestCase):
    def test_examples(self):
        self.assertEqual(f.follow("A","CRRCCRRCR")[1],"11111")
        self.assertEqual(f.follow("B","CRRCCRRCR")[1],"01010")
        self.assertEqual(f.follow("B","RRCR")[1],"010")

    def test_continuations(self):
        z = f.distinguish()
        self.assertFalse(z["flags"])
        self.assertEqual(z["witnesses"]["AC"],"CR")

    def test_induction(self):
        self.assertFalse(f.proof()["flags"])

    def test_operations_charge(self):
        state,log = f.build(1,45)
        self.assertEqual(len(log["reads"]),5)
        self.assertEqual(len(state[0]),24+3*5+4)
        self.assertEqual(state[3][2,3],0.)
