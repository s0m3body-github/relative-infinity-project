from unittest import TestCase
from . import local


class Site(TestCase):
    def test_apparatus(self):
        for n in range(1,9):
            self.assertFalse(local.measure(n)["flags"])
        self.assertEqual(local.measure(4)["rank"],2)
        self.assertEqual(local.measure(4)["success"],31/32)
