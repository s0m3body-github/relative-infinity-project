"""Guard the external observations and prevent evidence promotion by duplication."""
from unittest import TestCase
from . import audit


class Comparisons(TestCase):
    def test_directional_laser_and_common_factor(self):
        t = audit.lithium()
        self.assertAlmostEqual(t["predicted"], 0, delta=1.e-5)
        self.assertAlmostEqual(t["signed"]/t["sigma"], -.64, delta=.02)
        self.assertTrue(t["pass"])
        self.assertFalse(t["absent"]["pass"])
        self.assertAlmostEqual(t["conditional_MHz"], 546455143.*546474960.7/777210326.98, delta=1.e-6)

    def test_stationary_pairing(self):
        z = audit.sites()
        self.assertEqual(len(z), 2)
        m = z["madison-strontium-clock-gradient"]
        self.assertEqual(m["archive"]["runs"], 14)
        self.assertEqual([p["observed"] for p in m["points"]], [-12.4, -11.9])
        self.assertAlmostEqual(m["predicted"], -10.9073084995)
        for row in z.values():
            self.assertTrue(row["pass"])
            self.assertFalse(row["absent_pass"])

    def test_no_level_by_counting_reductions(self):
        self.assertEqual(audit.shared_level(["one", "one"]), 2)
        self.assertEqual(audit.shared_level(["one", "two"]), 3)
        self.assertIsNone(audit.shared_level([]))
