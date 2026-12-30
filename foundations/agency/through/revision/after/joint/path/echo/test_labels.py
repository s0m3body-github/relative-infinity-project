import unittest
from . import labels as a


class Labels(unittest.TestCase):
    def test_partitions(self):
        self.assertTrue(a.perfect(120))
        self.assertFalse(a.perfect(0))

    def test_composition(self):
        for j in (0,5,21,80,127):
            z=a.trial(str(j))
            self.assertLess(z["error"],1e-10)
            self.assertLessEqual(z["joint"],z["bound"]+1e-10)
            self.assertEqual(z["shared"],[0.,0.,1.])

    def test_no_flag(self):
        self.assertEqual(a.trial("0")["joint"],0.)
