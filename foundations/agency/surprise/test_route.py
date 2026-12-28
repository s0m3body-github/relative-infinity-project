from fractions import Fraction as F
import unittest

from . import relay as lab


class Route(unittest.TestCase):
    def test_mask(self):
        for p in (F(0),F(1,2),F(1)):
            law = lab.history(True,p)
            self.assertEqual(lab.accuracy(law),F(15,16)-F(7,8)*p)
            self.assertEqual(lab.accuracy(lab.history(False,p)), F(15,16))
        self.assertEqual(lab.history(False), lab.history(True))
        for kw in (dict(reveal=True),dict(seed=F(5,8))):
            self.assertNotEqual(lab.history(False,**kw), lab.history(True,**kw))

    def test_transfer(self):
        for write in (False,True):
            source = lab.history(write)
            for b in (F(0),F(83,196),F(1)):
                values = lab.deliver(source,b)
                self.assertEqual(values["own"],F(339,1024))
                self.assertEqual(values["send"],(1+b*F(49,64))/4)
                self.assertEqual(values["send"]>values["own"], b>F(83,196))
                self.assertEqual(values["send"]==values["own"], b==F(83,196))
                self.assertEqual(lab.deliver(source,b,rekey=True)["send"],F(1,4))

    def test_timing(self):
        for b in (F(75,196),F(83,196),F(13,28)):
            scores = lab.deliver(lab.history(True),b)
            self.assertEqual(scores["by_hit"]>max(scores["own"],scores["send"]),b==F(83,196))
