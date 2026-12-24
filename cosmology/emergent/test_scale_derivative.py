"""Controls for the small calibrated change on path B."""
import unittest
from . import scale_derivative as q


class Drift(unittest.TestCase):
    def test_silent(self):
        row = q.rate("AC",64,384,176,.04,0.)
        self.assertEqual(row["integral"],0.)
        self.assertAlmostEqual(row["direct"],0.,places=11)

    def test_nonzero(self):
        row = q.rate("AB",8,384,176,.04)
        self.assertGreater(row["integral"],0.)
        self.assertLess(abs(row["direct"]-row["integral"]),3.e-12)
        self.assertLess(abs(row["local"]-row["integral"]),1.e-15)

    def test_endpoint_control(self):
        v = q.trial("AC_4_384_176_4")
        a,b = [q.d.solve(q.d.TYPES["AC"],4,q.d.ALPHA/4,shift,176,384)
               for shift in (0.,.1)]
        diff = q.np.array(b["local"])-a["local"]
        self.assertLess(abs(v["integral"]-(diff[1]-diff[0])),2.e-14)
