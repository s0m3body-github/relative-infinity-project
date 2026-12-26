from unittest import TestCase
from . import targets as t


class Targets(TestCase):
    def test_reserved(self):
        self.assertEqual(len(t.NEW),12)
        self.assertEqual(set(t.NEW).intersection(t.OLD),set())
        self.assertEqual(set(t.NEW+t.OLD),set(range(104,121)))

    def test_missing(self):
        with self.assertRaises((KeyError,ValueError)):
            t.review({})

    def test_prior(self):
        self.assertEqual(t.previous(90,104)[1],.32374219067794874)
        with self.assertRaises(ValueError):
            t.previous(90,105)
