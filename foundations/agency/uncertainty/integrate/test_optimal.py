from unittest import TestCase
from . import optimal as f


class TestSigns(TestCase):
    def test_partial(self):
        self.assertEqual(f.witness(),"both")
        self.assertTrue(f.proof(4)["exact"])
