from unittest import TestCase
from . import local


class Site(TestCase):
    def test_idle_rails(self):
        p,q = local.supports()
        self.assertEqual((p[0]|p[1]).bit_count(),8)
        self.assertEqual((q[0]|q[1]).bit_count(),90)

    def test_apparatus(self):
        for n in range(1,9):
            self.assertFalse(local.measure(n)["flags"])
        self.assertEqual(local.measure(4)["rank"],2)
        self.assertEqual(local.measure(4)["success"],31/32)
