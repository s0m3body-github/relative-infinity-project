import unittest
from . import arrival as a


class Arrival(unittest.TestCase):
    def test_strict(self):
        self.assertEqual(a.labels([0.,2.,4.,6.],1.),2)
        self.assertEqual(a.labels([0.,2.,4.,6.],.999),4)
        self.assertEqual(a.labels([3.,3.,3.],0.),1)

    def test_sensor(self):
        rows=dict(A=dict(start=dict(P=0.,bt=0.)),B=dict(start=dict(P=2e-6,bt=3e-6)),
                  C=dict(start=dict(P=4e-6,bt=0.)))
        self.assertIn(("A","B"),a.groups(rows,("P",)))
        self.assertIn(("B","C"),a.groups(rows,("P",)))
        self.assertEqual(max(map(len,a.groups(rows,("P","bt")))),1)

    def test_control(self):
        data=a.read()
        old=data[32]
        self.assertAlmostEqual(a.summary(old,a.e.TAGS,(),"old_cadence")["radius"],29.88561,5)
        for group in (a.e.TAGS,a.e.EQUAL):
            base=a.summary(old,group,(),"arrival")
            measured=a.summary(old,group,("P","bt"),"arrival")
            self.assertLessEqual(measured["radius"],base["radius"])
