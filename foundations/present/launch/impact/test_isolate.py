import unittest
from .isolate_study import comparison


class Guard(unittest.TestCase):
    def test_equal_records_alone_do_not_suffice(self):
        a=[0.]*14
        b=list(a)
        b[12]=.01
        self.assertIn("work or impulse",comparison(a,b,0.,True))
        self.assertIn("interior",comparison(a,a,.001,True))
        self.assertFalse(comparison(a,a,.001,False))
