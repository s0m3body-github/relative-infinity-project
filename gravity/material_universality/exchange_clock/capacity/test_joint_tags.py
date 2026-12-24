import unittest

from . import tagloss as t


class JointCalibration(unittest.TestCase):
    def test_training_only(self):
        from . import joint_tags as j
        data = [(1.,4.), (3.,1.), (1.5,1.5), (1.5,1.5)]
        scores = {i:dict(training=a,early=b,other=i) for i,(a,b) in enumerate(data)}
        a = j.select(scores)
        self.assertEqual(a["joint"],[2,3])
        self.assertEqual(a["training"],[0])
        self.assertEqual(a["early"],[1])
        self.assertAlmostEqual(a["penalty"],1.5)
        for i,row in scores.items():
            row.update(other=-i,returns=None)
        self.assertEqual(j.select(scores),a)

    def test_previous_and_new_grid(self):
        from . import joint_tags as j
        self.assertEqual(len(set(j.GRID)),495)
        self.assertTrue(set(t.SPIN)<=set(j.SPIN))
        self.assertIn((30,180),j.GRID)
        with self.assertRaises(ValueError):
            j.reduce([])
        packet = j.trial(j.GRID.index((30,180)), (.3,))
        with self.assertRaises(ValueError):
            j.reduce([({"block":"0"},{"tags.json":packet})])
        z=j.readout(packet["rows"][0],t.score(packet["rows"][0]))
        self.assertAlmostEqual(z["pulls"]["undo/after"][6],-.97838878352)
        self.assertEqual(len(z["width_error"]),16)
        self.assertEqual(len(z["pulls"]["fixed/prior"]),13)
        self.assertEqual(len(z["pulls"]),len(t.PANELS)+3)
        mini = [({"block":"0"},{"tags.json":packet})]
        report=j.reduce(mini, ((30,180),), (.3,))
        self.assertEqual(report["count"],1)
        self.assertEqual(report["selection"]["all"]["penalty"],1.)
        with self.assertRaises(ValueError):
            j.reduce(mini*2, ((30,180),), (.3,))
