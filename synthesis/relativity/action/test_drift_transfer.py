import unittest

import numpy as np
from . import drift_transfer as dt, drift


class Transfer(unittest.TestCase):
    def test_explicit_covariance(self):
        rng = np.random.default_rng(349)
        A = rng.normal(size=(5, 15, 12))
        Q = np.linalg.qr(rng.normal(size=(15, 3)))[0]
        v, w = 3.2, 0.7
        # The visit offset has already been removed.
        A -= Q[:,:1] @ (Q[:,:1].T @ A)
        slope = Q[:,1:2] @ (Q[:,1:2].T @ A)
        curve = Q[:,2:] @ (Q[:,2:].T @ A)
        blocks = np.array([a.swapaxes(-1,-2) @ a for a in (A, A-slope, A-slope-curve)])
        C = np.eye(15) + (Q[:,1:] * [v, w]) @ Q[:,1:].T
        manual = (A.swapaxes(-1,-2) @ np.linalg.solve(C[None,:,:],A)).sum(axis=0)
        np.testing.assert_allclose(dt.mix(blocks.sum(axis=1), v, w), manual, atol=1e-10)
        value, scale = dt.objective(manual, v, w, len(A), 59, False)
        rss, vol = drift.fit(manual)
        self.assertAlmostEqual(value,rss+vol+len(A)*np.linalg.slogdet(C)[1])
        self.assertEqual(scale,1.)

    def test_training_excludes_held_fold(self):
        # A large change to the test response must not select its own noise law.
        rng = np.random.default_rng(180)
        a = rng.normal(size=(6, 25, 12))
        gram = np.array([z.swapaxes(-1,-2) @ z for z in (a, a[:,1:], a[:,2:])])
        hold = np.arange(6)==0
        before = dt.choose(gram[:,~hold].sum(axis=1),5,120)
        gram[:,0,-1,-1] += 1e5
        after = dt.choose(gram[:,~hold].sum(axis=1),5,120)
        self.assertEqual(before, after)
        self.assertTrue(all(x[-1] > 0 for x in after.values()))

    def test_linear_replay(self):
        design, thresholds, records = dt.design()
        for i,k in enumerate(dt.FOLDS):
            self.assertAlmostEqual(thresholds[0,i],drift.reference(1.)[k],places=4)
            np.testing.assert_allclose(design[0,i],drift.influence.load()["linear"][0].sum(axis=0),
                                       rtol=1e-8,atol=1e-7)
        self.assertEqual(len(records["visit"]),30)
        with self.assertRaises(ValueError):
            dt.reduce([])
