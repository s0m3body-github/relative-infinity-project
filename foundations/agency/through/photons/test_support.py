from unittest import TestCase
from .support import check,score


class Support(TestCase):
    def test_strict(self):
        for a,b in ((1.,.5),(1.,0.),(1000.,0.),(450.,12.)):
            summary = score([(b,a,1.,0.)],1.)
            self.assertEqual(summary["raw"],1)
            self.assertEqual(summary["excluded"],0)
            self.assertEqual(summary["disagree"],0)
        self.assertEqual(check(-1.,0.,1.,1.),(True,False,False))

    def test_ordinary(self):
        self.assertEqual(check(.95,.5,.75,.75),(True,False,False))
        self.assertEqual(check(.60,.54,.5,.5),(True,True,False))
        self.assertEqual(check(.60,.54,.5,.58),(True,True,True))
