"""One label set per input and explicit separation of the two source archives."""

import unittest
from . import g_records as r


class Records(unittest.TestCase):
    def test_inventory(self):
        for k in "AH":
            for g in (0, 4):
                files = [r.path(k, j, g) for j in range(113)]
                self.assertEqual(len(set(files)), 113)
                if g:
                    self.assertEqual(
                        [
                            sum(p.parent.name == key for p in files)
                            for key in ("outside", "upper", "low")
                        ],
                        [80, 17, 16],
                    )
                else:
                    self.assertTrue(all(f.exists() for f in files))
            self.assertNotEqual(r.path(k, 6, 0), r.control(k))

    def test_frozen(self):
        cases = r.frozen()
        self.assertEqual(len(cases), 6)
        self.assertEqual(len(cases[r.COMMON]["mix"]), 53)
        self.assertEqual(sum(float(k.split("/")[1]) > 0 for k in cases), 3)
        for t in cases.values():
            self.assertAlmostEqual(sum(w for _, w in t["mix"]), 1.0)
            self.assertEqual(t["level"], 1.25)
