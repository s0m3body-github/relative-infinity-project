"""Arithmetic proofs use integer or rational endpoints."""
from unittest import TestCase
from . import reliability as cert


class ReliabilityTest(TestCase):
    def test_exact_collision(self):
        self.assertTrue(cert.alias()["bracket"])
        self.assertLess(cert.alias()["angle"],.045)

    def test_old_endpoints(self):
        for n in range(18):
            self.assertEqual(cert.position(n,30),cert.flight.box(n,30))

    def test_no_contact(self):
        self.assertEqual(cert.window(-4,0,64),(0,0))

    def test_all_future_reads(self):
        self.assertFalse(cert.uncleared()["flags"])

    def test_induction(self):
        self.assertFalse(cert.induction()["flags"])

    def test_trigonometric_orientation(self):
        for x in (0,cert.U,2*cert.U):
            for f in (True,False):
                a,b = cert.trig(x,f)
                self.assertLessEqual(a,b)
                self.assertLess(b-a,10**6)
