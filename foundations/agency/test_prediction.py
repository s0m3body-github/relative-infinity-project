from unittest import TestCase
import numpy as np
from . import prediction as p


class Prediction(TestCase):
    def test_persistent(self):
        for kind in ("cell","chain"):
            z = p.machine(0,63,0,63,kind)
            self.assertEqual(int(z["action"]),62)
            self.assertEqual(int(z["errors"]),1)
            self.assertEqual(int(p.machine(0,63,0,0,kind)["action"]),0)

    def test_physical_cell(self):
        for kind, word in (("cell",4),("chain",0)):
            z = p.machine(0,0,0,63,kind,flip="original")
            self.assertEqual(int(z["action"]),word)

    def test_equivalent_history(self):
        u = np.arange(64,dtype=np.uint8)
        for mask in (0,1,63):
            for cut in ("out","back","live"):
                a = p.machine(u,42,19,mask,"cell",cut)
                b = p.machine(u,42,19,mask,"chain",cut)
                np.testing.assert_array_equal(a["action"],b["action"])
                np.testing.assert_array_equal(a["errors"],b["errors"])
                self.assertEqual(len(set(a["action"])),64)
