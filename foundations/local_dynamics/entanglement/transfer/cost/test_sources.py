"""Regression checks for the post hoc source comparison."""
import unittest
import numpy as np
from .. import frames,receiver
from . import sources,device


class SourceChecks(unittest.TestCase):
    def test_population_and_correlations(self):
        for name,state in zip(("AB","BC"),frames.source(),strict=True):
            versions = sources.versions(name,state)
            for k,rho in versions.items():
                np.testing.assert_allclose(rho.trace(),1.,atol=1.e-12,rtol=0.)
                self.assertGreaterEqual(np.linalg.eigvalsh(rho).min(),-1.e-12)
                if k in ("optical","twirled"):
                    self.assertAlmostEqual(sources.fidelity(rho),sources.fidelity(state),places=12)
                else:
                    np.testing.assert_allclose(sources.aligned(rho),receiver.link(name),atol=1.e-10,rtol=0.)
            np.testing.assert_allclose(versions["populations"].diagonal(),sources.populations(name),
                                       atol=1.e-12,rtol=0.)
            np.testing.assert_allclose(versions["aligned"],frames.pair(receiver.link(name)))

    def test_unchanged_sources(self):
        for source in ("optical","aligned"):
            left,_ = device.corners(source,"average","accepted")
            right,_ = device.source_corners(device.links(source),"average","accepted")
            np.testing.assert_allclose(left,right,atol=1.e-13,rtol=0.)

    def test_original_filter_column(self):
        inputs = sources.targets()
        self.assertAlmostEqual(inputs["AB"][0],.815369181716,places=11)
        self.assertAlmostEqual(inputs["BC"][1],.00187845914655,places=11)
