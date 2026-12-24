"""Controls are the printed measurements and captions, before any fits."""
import unittest


class Source(unittest.TestCase):
    def test_graph(self):
        from .source import graph
        series = graph()
        self.assertEqual(list(series["plus"]),list(range(2,16)))
        self.assertIn(8,series["minus"])
        self.assertIn(10,series["mixed"])
        self.assertAlmostEqual(series["plus"][9][0],.296,delta=.001)
        self.assertAlmostEqual(series["plus"][9][1],.012,delta=.001)
        self.assertAlmostEqual(series["plus"][2][0],.600,delta=.001)
        for family in series.values():
            self.assertTrue(all(0<s<.03 and 0<v<1 for v,s in family.values()))

    def test_tables(self):
        from .source import tables
        data = tables()
        self.assertEqual(len(data["three"]),6)
        self.assertEqual(len(data["eight"]),16)
        self.assertEqual(len(data["six"]),12)
        # Keep the first discrepant printed trial count intact.
        self.assertEqual(data["six"][0][2:7],[117,1,52,62,1])
        for n,key in ((3,"three"),(6,"six"),(8,"eight")):
            for j,row in enumerate(data[key]):
                self.assertEqual(row[:2],[1+2*(j//2),-2*(((j+1)//2)%n)])
