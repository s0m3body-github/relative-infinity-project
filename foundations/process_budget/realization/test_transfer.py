from unittest import TestCase
from . import transfer as t


class Transfer(TestCase):
    def test_receipt(self):
        self.assertEqual(len(t.tables("band")),6)
        self.assertEqual(len(t.tables("fine")),2)
        self.assertEqual(t.target(90,27)[1],"0.1930610027671404")
        self.assertEqual(len(t.target(90,29)),4)

    def test_old_witness_is_limited(self):
        for s in (1,2):
            r = t.fixed(s)
            self.assertTrue(all(r["calibration"][j]["robust"] for j in ("40","40b")))
            self.assertFalse(r["calibration"]["90"]["accepted"])
            self.assertGreater(r["intermediate"]["13.5"]["worst"],.01)

    def test_bad_solution(self):
        with self.assertRaises(ArithmeticError):
            t.validate("fine",2,[0]*18)
