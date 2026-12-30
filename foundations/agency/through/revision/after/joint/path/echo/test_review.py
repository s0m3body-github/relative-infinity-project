import unittest
from . import review as a


class Full(unittest.TestCase):
    def test_selected(self):
        for key in a.archive("certificate")["audit"]["examples"]:
            for mode in a.r.NOISE:
                a.selected(key,mode)

    def test_reference(self):
        self.assertEqual(a.archive("phase")["audit"]["example"]["1/0.0"],[0.,0.])
        self.assertGreater(a.archive("phase")["audit"]["example"]["2/0.0"][0],0.)
        self.assertGreater(a.archive("energy")["audit"]["rare"]["shared"],
                           a.archive("energy")["audit"]["rare"]["claim"])
