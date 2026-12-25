import unittest

from .calibration import check as m


class Proof(unittest.TestCase):
    def test_counts(self):
        self.assertEqual(m.counts(1024)["states"],241169)
        self.assertEqual(m.certificate(128,0,1),5)

    def test_identity(self):
        lo,hi = m.power(m.F(1))
        self.assertLessEqual(lo,m.Z//4)
        self.assertGreaterEqual(hi,m.Z//4)
        self.assertEqual(m.tight()["station"],174)
