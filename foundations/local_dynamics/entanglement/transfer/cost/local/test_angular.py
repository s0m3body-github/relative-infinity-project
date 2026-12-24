"""Directional errors are fixed before the narrow windows are read."""
import unittest
import numpy as np
from .. import device
from . import angular as a, link


class Directions(unittest.TestCase):
    def test_equal_control(self):
        rows = a.experiment("diffusion","count","redistribute","accepted","detector")
        for w,(cells,obs) in rows.items():
            signed = a.residuals(cells,obs,np.full((1,9),1/9))[0]
            direct = device.observables(cells.mean(axis=(0,1)))
            pred = np.concatenate([direct[group] for group in obs])
            values,errors = np.array([s for group in obs.values() for s in group.values()]).T
            np.testing.assert_allclose(signed,(pred-values)/errors,atol=1.e-11)
            self.assertEqual(len(signed),18 if w==15 else 8)
            if w==15:
                self.assertAlmostEqual(direct["pooled"][0],.7194792228284,places=10)
        self.assertAlmostEqual(a.readout(rows,np.full((1,9),1/9))[0,30],-2.977,delta=.003)

    def test_nested_and_frozen(self):
        data = a.experiment("perfect","count","redistribute","accepted","shared")
        first = a.search(data,3,False)
        second = a.search(data,6,False)
        self.assertEqual(first["tested"],100)
        self.assertLessEqual(second["fit"],first["fit"]+1.e-10)
        for k in (12.5,10.,7.5):
            for obs in data[k][1].values():
                for label in obs:
                    obs[label] = (0.,.0001)
        shifted = a.search(data,3,False)
        self.assertEqual(shifted["directions"],first["directions"])
        self.assertEqual(shifted["all_windows"],0)

    def test_paired(self):
        for k in link.LINKS:
            rho,available = a.prepared(k,10.,"perfect","count","paired")
            self.assertTrue(available)
            self.assertAlmostEqual(link.read(rho,1.),link.target(k,10.,True)[0])
