"""Reduced runs of the measured-wiring cascade and the balance wrapper."""
import unittest
from foundations.agency.aspect.index import living,balance,consistent


class LivingTest(unittest.TestCase):
    def test_living(self):
        living.BURN,living.EVENTS,living.RESET,living.READ = 16,(8,24),8,24
        out = living.run("macaque71:real:equal:2.5:1")
        self.assertEqual(sum(b["events"] for b in out["bins"].values()),2*24)
        self.assertEqual(out["nodes"],71)
        for b in out["bins"].values():
            self.assertLessEqual(b["decided"],71*max(b["events"],1))

    def test_balance(self):
        consistent.BURN,consistent.AFTER = 32,32
        out = balance.run("0.6:0.5:4.0:1")
        self.assertEqual(consistent.LINK,.6)
        self.assertTrue(0<=out["silenced_side_restored"]<=1)


if __name__=="__main__":
    unittest.main()
