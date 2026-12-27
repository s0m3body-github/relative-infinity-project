from unittest import TestCase
from . import joint as j


class Together(TestCase):
    def test_paths(self):
        for i in range(4):
            self.assertFalse(j.paths(i,"X",3))
            self.assertTrue(j.paths(i,"X",4))

    def test_symmetry(self):
        paths = [j.paths(i,"X",4)[0] for i in range(4)]
        for a in range(4):
            for b in range(4):
                if a!=b:
                    self.assertEqual(j.edge(a,paths[a],b,paths[b]),j.edge(b,paths[b],a,paths[a]))

    def test_plain(self):
        self.assertEqual(j.probabilities((0,0),0),[1,0,0,0])
        self.assertEqual(j.probabilities((0,0),1),[0,0,0,1])
        self.assertEqual(j.probabilities((2,1),1),[.25]*4)
