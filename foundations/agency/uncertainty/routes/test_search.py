from fractions import Fraction as F
from unittest import TestCase
from . import search as s


class Exclusion(TestCase):
    def test_polarity_and_tolerance(self):
        for bit in (0,1):
            reader = s.Scan(2,1)
            for x in (bit,bit,bit,1-bit):
                reader.ingest(x)
            self.assertEqual(reader.port,0)
            reader.ingest(1-bit)
            self.assertEqual(reader.port,1)
            for x in (0,0,1,1):
                reader.ingest(x)
            self.assertTrue(reader.excluded)

    def test_exact(self):
        self.assertEqual(s.law(2,0,4)[4], F(3,4))
        self.assertEqual(s.law(1,1,4)[4], F(5,8))
        for m in (1,2,3):
            for e in (0,1):
                expected = s.law(m,e,11)
                for t in range(12):
                    self.assertEqual(s.optimal(m,e,t),expected[t])
                    self.assertGreaterEqual(s.fixed(m,e,t),expected[t])
