from unittest import TestCase
import numpy as np
from . import reader_replay as a
from . import resupply as r


class Timing(TestCase):
    def test_quiet_between_events(self):
        for part in a.PARTS[1:]:
            case = r.configure(part)
            state,log = a.prepare(case)
            h,p,act = a.initial(case)
            self.assertAlmostEqual(h,r.world.totals(*state)[0],10)
            self.assertAlmostEqual(act,r.world.totals(*state)[1],10)
            if case["mode"] in r.WIRED:
                for j in range(len(log["reads"])-1):
                    sample = log["times"][7+4*j]
                    x = state[0]
                    self.assertGreater(x[log["clears"][j]]+sample,19)
                    self.assertGreater(x[log["reads"][j+1][0]]-sample/3,19)

    def test_old_ledger_counterexample(self):
        c = r.configure("equal-0")
        self.assertAlmostEqual(r.w.launch(c)[2]-a.initial(c)[2],1.e-5,11)

    def test_equivalent_steps(self):
        state,log = a.prepare(r.configure("cut-0"))
        t = np.array(log["times"])
        replay = a.integrate(*(x.copy() for x in state),t,128)[0]
        old = r.world.integrate(*(x.copy() for x in state),t,128)[0]
        np.testing.assert_allclose(replay,old,atol=5.e-7,rtol=0.)
