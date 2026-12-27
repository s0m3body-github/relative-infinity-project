from unittest import TestCase
from . import address as a


class Fitted(TestCase):
    def test_words(self):
        for d in (1, 2, 3, 5):
            word = a.cycle(d)
            self.assertEqual(len(word),d**3+2)
            self.assertEqual(len({word[i:i+3] for i in range(d**3)}),d**3)

    def test_witness(self):
        for rows in ([0,0,0],[0,0,4]):
            for mode in ("fixed","shared","site"):
                self.assertTrue(a.demonstrate(5,rows,mode)["agrees"])
