"""An extra perfect check can introduce an irreversible logical error."""
from unittest import TestCase
from . import witness as w


class Witness(TestCase):
    def test_components(self):
        for a in "IXYZ":
            self.assertEqual(w.residue(a*4, a*4), a*4)
        self.assertEqual(w.residue("XYZI", "YZXI"), "XZII")

    def test_extra(self):
        row = w.audit(9)
        self.assertGreater(row["hurt"], row["help"])
        self.assertGreater(row["help"], 0)
        self.assertEqual(row["hurt_case"]["after"] == "I", False)
        self.assertEqual(row["hurt_case"]["before"], "I")
