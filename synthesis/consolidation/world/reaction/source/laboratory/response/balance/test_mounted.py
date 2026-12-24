"""Keep both independent integrations and the earlier failing tolerance live."""
import unittest
import numpy as np
from . import mounted as m


class Mounted(unittest.TestCase):
    def test_curvature(self):
        for i in range(2):
            b = np.linspace(0.,.16,3201)
            c,upper,far = m.instrument(i,"main",3,b)
            row = m.a.measure(i,"main",3)
            self.assertAlmostEqual(c,row["coefficient"],places=7)
            self.assertLess(far,.16)
            self.assertGreaterEqual(upper[0]/c,1.-1.e-10)
            # Direct volume calculations at both off-grid mixture radii.
            for x,v in zip(m.a.B[1:],row["spring"][1:]):
                self.assertLessEqual(v/row["inertia"],upper[np.searchsorted(b,x)-1]+1.e-8)

    def test_old_sensitivity(self):
        self.assertIn("main/refine",m.PREVIOUS["flags"])
        self.assertEqual(len(m.PREVIOUS["profiles"]),len(m.a.MODES))
        self.assertTrue(m.PREVIOUS["tests"]["ok"])
        self.assertTrue(m.CHECK["results"]["1_full_high_corrected"]["excludes"])
