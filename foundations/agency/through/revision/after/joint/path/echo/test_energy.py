import unittest
from . import energy as e


class Energy(unittest.TestCase):
    def test_one(self):
        for j in range(11):
            self.assertLessEqual(e.vacuum(j/10,j),float(e.cost(e.F(j,10)))+1e-12)
        self.assertLess(e.cost(e.F(1,100)),e.F(22,100))

    def test_shared(self):
        for i in range(3):
            self.assertLess(e.memory(i,3)["error"],1e-11)
        self.assertGreater(e.rare(.01,4)["shared"],e.rare(.01,4)["claim"])

    def test_loss(self):
        a=e.budget(0,"0.01",1,.999,"exchange")
        self.assertEqual(a["counts"],[33401906]*3)
        self.assertIsNone(e.budget(0,"0.01",1,.999,"any")["counts"][0])
