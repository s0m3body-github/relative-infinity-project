from unittest import TestCase
from . import patch


class Patch(TestCase):
    def test_two_incompatible_local_outcomes(self):
        self.assertTrue(patch.read([0,0],4))
        self.assertFalse(patch.read([0,2],4))
        self.assertTrue(patch.read([0,2],4,shared=False))

    def test_hidden_and_exterior(self):
        self.assertFalse(patch.read([0,0,4],5))
        self.assertTrue(patch.read([0,17,27],5))
        self.assertEqual(patch.allowed(4),14*4+2*2)

    def test_repeated_triples(self):
        self.assertEqual(patch.read([0,14,4],5),True)
        self.assertEqual(patch.allowed(3),16)
