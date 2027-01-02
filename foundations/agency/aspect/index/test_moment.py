"""Reduced runs of the settling, conflict and sampler studies."""
import unittest
import numpy as np
from foundations.agency.aspect.index import moment,conflict,sampler


class MomentTest(unittest.TestCase):
    def test_settling(self):
        moment.BURN,moment.SETTLE,moment.AFTER,moment.LAG,moment.TIMES = 32,96,160,64,(0,32)
        out = moment.run("4.0:0.0:1")
        self.assertLess(out["silent_overlap"],.2)
        self.assertEqual(set(out["restored"]),{"one","both"})
        self.assertEqual(len(out["decided"]),2)

    def test_conflict(self):
        conflict.BURN,conflict.AFTER = 600,64
        out = conflict.run("0.3:1")
        self.assertTrue(0<=out["kept"]<=16 and out["changes_at_the_joined_modules"]>=0)

    def test_sampler(self):
        text = sampler.corpus()
        self.assertGreater(len(text),50000)
        self.assertTrue(set(text)<=set(sampler.LETTERS))
        model = sampler.tables(text[:20000],3,1.)
        self.assertEqual(sampler.draw(model,"the",.999999) in sampler.LETTERS,True)
        self.assertAlmostEqual(float(model[0][""][-1]),1.)
        sampler.TRIALS,sampler.STEPS,sampler.LAGS = 12,300,(4,16,64,256)
        out = sampler.run("2:1.0:1")
        self.assertEqual(len(out["steps_until_the_same"]["kept"]),out["events"])
        self.assertTrue(all(0<=v<=1 for v in out["still_differing"]["reset"]))


if __name__=="__main__":
    unittest.main()
