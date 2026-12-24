"""Direct circuit, acceptance and calibrated limits before testing anisotropy."""
import unittest
import numpy as np
from .. import frames,receiver
from . import device as d


class DeviceControls(unittest.TestCase):
    def test_outcome_limit_before_conditioning(self):
        from .joint import outcome_bound
        # A mixture can exceed the best mean of the individually conditioned rows.
        n = np.array([[.9,.01],[.01,.9]])
        mass = np.array([[1.,.1],[.1,1.]])
        bound = outcome_bound(n,mass)
        self.assertGreater(bound,(n/mass).mean(axis=1).max())
        for w in np.linspace(0.,1.,21):
            weights = np.array([w,1.-w])
            self.assertLessEqual(np.mean((weights@n)/(weights@mass)),bound+1e-14)
        with self.assertRaises(ValueError):
            outcome_bound(n,mass*0)
        self.assertAlmostEqual(outcome_bound(n,np.ones_like(n)),n.mean(axis=1).max())

    def test_archived_frame(self):
        for source in ("optical","aligned"):
            cell,meta = d.corners(source,"budget","rounded")
            expected = frames.transfer(*d.links(source),True,True)
            est,accepted = d.pool(cell.mean(axis=(0,1)))
            np.testing.assert_allclose(est,expected[0],atol=1.e-12)
            np.testing.assert_allclose(accepted,expected[1],atol=1.e-12)
            self.assertLess(meta["projection"],1.e-12)

    def test_lost_trials(self):
        for stage in range(2):
            for mode in d.BAR:
                m = d.detector(stage,mode,False)
                self.assertTrue(np.all(m>=0))
                self.assertTrue(np.all(m.sum(axis=1)<=1+1e-12))
                if mode in ("rounded","measured"):
                    np.testing.assert_allclose(m.sum(axis=1),1.)
                elif mode=="accepted":
                    self.assertTrue(np.all(m.sum(axis=1)<.95))
            np.testing.assert_allclose(d.detector(stage,"accepted",True).sum(axis=1),1.)

    def test_constant_timing(self):
        for key in d.TIMES:
            w,shift = d.channels(key)
            self.assertAlmostEqual(w[0,0],1.)
            self.assertLessEqual(np.max(abs(w)),1.+1e-12)
            self.assertGreaterEqual(shift,0.)

    def test_axis_average(self):
        state = d.links("optical")[0]
        avg = np.mean([d.hit(state,p,.12) for p in frames.S],axis=0)
        np.testing.assert_allclose(avg,frames.depolarize(state,.12,1),atol=1.e-14)
        for n in (12,24):
            w = d.mix(n)
            np.testing.assert_allclose(w.sum(axis=1),1.)
            self.assertTrue(np.all(w>=0))
            self.assertEqual(len(w),(n+1)*(n+2)//2)

    def test_full_report(self):
        import json
        from .batch import exposure_error
        row = d.run("aligned","average","accepted")
        self.assertIn("isotropic",row["fixed"])
        self.assertEqual(len(row["fixed"]["isotropic"]["outcomes"]),4)
        self.assertEqual(len(row["fixed"]["isotropic"]["six"]),6)
        live = row["fixed"]["isotropic"]
        self.assertEqual(exposure_error(live,json.loads(json.dumps(live)))[0],0.)

    def test_matched_time_history(self):
        baseline = np.exp(-(np.arange(1,1000)/5300)**1.1)
        a,_ = d.corners("optical","average","accepted")
        b,_ = d.corners("optical","average","accepted",baseline)
        np.testing.assert_allclose(a,b,rtol=0.,atol=1.e-13)
        lo,_ = d.corners("optical","average","accepted",np.zeros(999))
        hi,_ = d.corners("optical","average","accepted",np.ones(999))
        mix,_ = d.corners("optical","average","accepted",np.full(999,.25))
        np.testing.assert_allclose(mix,lo*.75+hi*.25,rtol=0.,atol=1.e-13)
        with self.assertRaises(ValueError):
            d.channels("average",np.ones(998))
