"""Use the two pre-existing end-to-end predictions as absolute controls."""
import unittest
import numpy as np
from ... import frames
from .. import sources,device
from . import link as m


class Tests(unittest.TestCase):
    def test_source(self):
        for k,rho in zip(m.LINKS,frames.source()):
            x = m.optical(k,15.,True,1.,.90)
            np.testing.assert_allclose(x,rho,rtol=0.,atol=1.e-13)
            for strength in (0.,.5,1.):
                out = m.phase(x,strength)
                self.assertGreaterEqual(np.linalg.eigvalsh(out).min(),-1.e-13)
                np.testing.assert_allclose(out.diagonal(),rho.diagonal())
                self.assertAlmostEqual(m.read(x,strength),sources.fidelity(out))
        self.assertAlmostEqual(m.target("AB",15.,True)[0],.815369181716)

    def test_delay_and_gate(self):
        for name in m.LINKS:
            for shape in ("flat","linear","diffusion","archive"):
                vals = m.visibilities(name,shape)
                self.assertAlmostEqual(vals[15.],.90,places=10)
                self.assertTrue(all(.89<=v<=1. for v in vals.values()))
                self.assertGreaterEqual(vals[7.5],vals[15.])
        for site in ("alice","bob","charlie"):
            for axis in ("XY","Z"):
                self.assertTrue(.75<m.gain(site,axis)<=1.)

    def test_linear_interpolation_before_selection(self):
        s = m.history("redistribute")
        rho = frames.source()
        points = m.responses(rho,s,"accepted")
        fixed = device.source_corners(rho,"average","accepted",s)[0].mean(axis=(0,1))
        np.testing.assert_allclose(points[1,1],fixed,atol=1.e-13,rtol=0.)
        case = tuple(m.phase(x,r) for x,r in zip(rho,(.23,.86)))
        expected = device.source_corners(case,"average","accepted",s)[0].mean(axis=(0,1))
        y = m.mix(points,np.array([.23]),np.array([.86]))
        np.testing.assert_allclose(expected,y[0],rtol=0.,atol=1.e-12)
        self.assertAlmostEqual(device.report(fixed)["pooled"]["X"]["predicted"],.7194792228284)

    def test_input_split(self):
        for k in m.LINKS:
            v = m.optical(k,15.,True,1.,.90)
            q = m.factor(v,m.target(k,15.,True)[0])
            self.assertTrue(.8<q<1.)
            self.assertAlmostEqual(m.read(v,q),m.target(k,15.,True)[0])
