"""Independent tests of signs, current integration, memory and quadrature."""
import unittest
import numpy as np


class Circulation(unittest.TestCase):
    def test_operator_and_evolution_match_direct_velocity(self):
        from . import band
        from .. import spectral
        for tag in ("forward","backward","fixed","turn30"):
            out=band.block(tag,2.,3,4,96,band.nodes(4))
            want=spectral.solve(tag,2.,3,4,4,96,"gauss")
            np.testing.assert_allclose(np.mean(out["position"],axis=0),want["position"],atol=2e-10)
            np.testing.assert_allclose(np.mean(out["excited"],axis=0),want["excitation"],atol=2e-10)
            np.testing.assert_allclose(np.cumsum(np.add.reduce([out[q] for q in
                ("ground_current","excited_current","interference")]),axis=1),
                out["position"],atol=1e-10)
            for name in ("dephase","reset"):
                np.testing.assert_allclose(out[name][:,0],out["position"][:,0],atol=2e-10)
            self.assertLess(out["unitary_error"],1e-10)

    def test_reset_and_static(self):
        from . import band
        fixed=band.block("fixed",1.,3,4,96,band.nodes(8))
        for key in ("position","dephase","reset"):
            np.testing.assert_allclose(fixed[key].mean(axis=0),0.,atol=2e-10)
        out=band.block("forward",1.,3,4,96,band.nodes(8))
        self.assertGreater(abs(out["position"][:,-1].mean()-out["reset"][:,-1].mean()),.01)

    def test_interlaced_momenta(self):
        from . import grid
        ks=grid.nodes(48)
        x=np.cos(12*ks)
        y=np.column_stack([x,2*x])
        q=grid.spread(y)
        self.assertGreater(q["12"]["max_shift"],.5)
        self.assertLess(q["24"]["max_shift"],1.e-10)
        self.assertAlmostEqual(q["48"]["max_shift"],0.)
        with self.assertRaises(ValueError):
            grid.spread(y[:-1])
