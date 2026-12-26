from unittest import TestCase
from . import reports


class Reports(TestCase):
    def test_reversed(self):
        self.assertEqual(len(reports.witness([60,80],[90,100],3,1)),2)
        self.assertEqual(len(reports.witness([60,80],[90,100],3,-1)),0)

    def test_touching(self):
        self.assertEqual(reports.witness([50],[56],3,1),[])
        self.assertEqual(reports.witness([50],[56],3,1,closed=True),[(0,0)])
        self.assertEqual(reports.best_case([50],[56],3,1),1)
        self.assertEqual(reports.best_case([50],[55],3,1),0)
        self.assertEqual(reports.witness([204],[268],32,1,closed=True),[(0,0)])

    def test_avoid_reuse(self):
        self.assertEqual(len(reports.witness([30],[80,90],1,1)),1)
