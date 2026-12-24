import unittest
from . import white as w


class Stars(unittest.TestCase):
    def test_inertia(self):
        for key in ["secondary", "577", "581", "582"]:
            s = w.stellar(key, 1024)
            self.assertAlmostEqual(
                s["base"] / w.b.c.orbits.load(key)[0], 1.0, delta=0.002
            )
            self.assertAlmostEqual(w.inertia(s, 1e-10, "stress"), s["base"], places=8)
            self.assertGreater(w.inertia(s, 1e-4, "stress"), w.inertia(s, 1e-4, "bare"))

    def test_same_geometry(self):
        ids, rows = w.inputs()
        self.assertEqual(len(set(ids)), 820)
        z = w.evaluate("common", "stress", 256, ids[:10], rows[:10])
        a = z["named"]["roche"]
        b = z["named"]["wide"]
        self.assertIsNone(a["common_spin"])
        self.assertIsNotNone(b["common_spin"])
        self.assertTrue(b["linked"])
        self.assertLess(b["scores"]["junction-spectrum"]["eight"]["square"], 15.51)
        self.assertGreater(b["scores"]["junction-spectrum"]["eleven"]["square"], 19.68)
        self.assertLess(z["max_change"], 0.001)
        self.assertRaises(ValueError, w.reduce, [])
