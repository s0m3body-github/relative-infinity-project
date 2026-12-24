import unittest
import numpy as np


class DepthTest(unittest.TestCase):
    def test_grid_and_reversal(self):
        from . import depth, ledger, perturb
        for name in depth.MODELS:
            cfg=depth.config(name)
            with self.assertRaises(ValueError):
                ledger.reduce([],cfg)
            for bits in (36,40,44):
                if 'trace' in cfg:
                    x,y=perturb.words(bits)
                    np.testing.assert_array_equal(x[:-1]+y[:-1],bits+4)
                for d in (6,26):
                    result=cfg.get('trace',ledger.trace)(128,.15,2.**-d,'phase',bits,.23,cfg['kind'],reverse=True)
                    self.assertLess(result['gauge'],1.e-11)
                    self.assertLess(result['analytic'],1.e-10)
                    self.assertTrue(np.isfinite(result['values']['lift']).all())
                    self.assertEqual(len(result['values']['fall']),len(cfg.get('rules',ledger.RULES)))

    def test_no_training_leak(self):
        from .depth import original_windows
        rows={'150/6/phase/36/512':{}, '150/26/phase/36/512':{}}
        data=original_windows(dict(rows=rows))
        self.assertEqual(list(data['rows']),['150/6/phase/36/512'])
        self.assertEqual(len(rows),2)
