import unittest
from . import closure as q


class Closure(unittest.TestCase):
    def test_units(self):
        v=q.e.archive("flux")["AB_light_192_500_32_4"]
        row=q.summarize(v)
        self.assertAlmostEqual(row["gain"],.0004724936137423384,12)
        self.assertAlmostEqual(row["per_mass"],.00039025362314087453,12)
        self.assertFalse(row["below_gain"])
        self.assertGreater(row["ratio"],1.)
        self.assertEqual(set(row["local"]),{"5","7","9"})

    def test_ends(self):
        rows=q.e.archive("flux")
        self.assertTrue(q.summarize(rows["AB_light_1792_500_32_4"])["no_wrap"])
        self.assertIsNone(q.summarize(rows["AB_light_192_300_32_4"]))
        self.assertNotEqual(q.summarize(rows["AB_light_192_500_32_4"])["gain"],
                            q.summarize(rows["AB_light_192_500_32_4"],"half")["gain"])

    def test_comparisons(self):
        rows=q.e.archive("flux")
        panel={k:q.summarize(rows[k]) for k in ("AB_light_192_500_16_4",
            "AB_light_192_500_32_4","AB_light_192_500_32_8","AB_light_384_500_32_4")}
        q.changes(panel)
        self.assertIn("mesh",panel["AB_light_192_500_32_4"])
        self.assertIn("cadence",panel["AB_light_192_500_32_8"])
        self.assertNotIn("mesh",panel["AB_light_384_500_32_4"])
