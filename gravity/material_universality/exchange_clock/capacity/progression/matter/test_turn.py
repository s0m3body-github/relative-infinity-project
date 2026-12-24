"""An apsidal check independent of any stellar or radio fit."""
import unittest


class TurningPoints(unittest.TestCase):
    def test_schwarzschild_control_and_leading_limit(self):
        from . import turn
        p,e=50000.,.34
        example=turn.compare(p,e,2.e-13)
        self.assertLess(example["product_control_turns"],2.e-10)
        for law,coefficient in (("gr",3.),("add",2.),("smooth",3.)):
            self.assertAlmostEqual(example["rows"][law]["turns"]*p,coefficient,delta=.003)
            self.assertLess(example["rows"][law]["radius_error"],1.e-9)
