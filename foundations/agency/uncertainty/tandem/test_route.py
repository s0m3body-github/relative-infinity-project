from unittest import TestCase
from . import route


class Deadline(TestCase):
    def test_two_paths(self):
        for direct in (0,1):
            row = route.run(1,direct,0.,1.,0.)
            self.assertFalse(row["flags"])
            self.assertEqual(row["reach"],[True,bool(direct)])
            self.assertAlmostEqual(row["motion"],.5+(1+direct)/2**2.5)

    def test_silence(self):
        self.assertEqual(route.run(4,1,1.,1.,0.)["motion"],0)
