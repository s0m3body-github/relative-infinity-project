import unittest
import numpy as np
from .backward_ladder import LEVELS, switch_off
from .backward_yields import split_yields
from quantum.electron_current.collision_light.readout import SPIN_WEIGHTS


class BackwardLadder(unittest.TestCase):
    def test_only_one_spin_of_one_wave_is_restored(self):
        base = [[1,2,[.1,.2],[.3,.4],.01]]
        fit = [[1,2,[.5,.6],[.7,.8],.01]]
        self.assertEqual(switch_off(base,fit,0),[[1,2,[.1,.2],[.7,.8],.01]])
        self.assertEqual(switch_off(base,fit,1),[[1,2,[.5,.6],[.3,.4],.01]])
        with self.assertRaises(ValueError):
            switch_off([[1,3,*base[0][2:]]],fit,0)
        self.assertEqual(fit[0][2],[.5,.6])

    def test_interference_is_included_in_signed_yields(self):
        rng=np.random.default_rng(42)
        a,b=[rng.normal(size=(4,4,2))+1j*rng.normal(size=(4,4,2)) for _ in range(2)]
        def two_yields(terms):
            v=abs(terms.sum(axis=0))**2 @ SPIN_WEIGHTS
            return np.array([v[1],v[2]+2*v[3]])
        np.testing.assert_allclose(split_yields(a,b).sum(axis=(0,2)),two_yields(b)-two_yields(a))

    def test_profile_keeps_disconnected_bands_and_intersections(self):
        from .backward_profile import feasible
        bands=np.array([[[-1.,0.,1.],[4.,0.,-1.]]])
        np.testing.assert_allclose(feasible(bands,[-3.,3.]),[[-2.,-1.],[1.,2.]])
        excluded=np.concatenate((bands,[[[.25,0.,-1.],[1.,0.,0.]]]))
        self.assertEqual(feasible(excluded,[-3.,3.]),[])

    def test_one_target_angular_momentum_varies_at_each_step(self):
        counts=[(*v,*([0]*(6-len(v)))) for v in LEVELS.values()]
        self.assertEqual(counts[0],(10,9,8,7,0,0))
        self.assertEqual(counts[-1],(10,9,8,7,6,6))
        self.assertTrue(all(sum(a!=b for a,b in zip(left,right))==1
                            for left,right in zip(counts,counts[1:])))
