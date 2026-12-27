from unittest import TestCase
from . import mark as m


class Intervention(TestCase):
    def test_inverse(self):
        for state in range(32):
            for blank in (0,1):
                y,b = m.contact(state,blank)
                self.assertEqual(m.contact(y,b,True),(state,blank))

    def test_delivery(self):
        for mode,score in (("idle",0),("flip",1),("stamp",1)):
            self.assertEqual(m.experiment(5,[16,0,0],mode)[1],score)
        self.assertEqual(m.experiment(5,[16,0,0],"stamp",mask=1)[1],0)
