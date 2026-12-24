"""Combine complete new sectors with direct open packet columns, without interpolation."""

import unittest
from pathlib import Path
import numpy as np
from . import geometry_detector as gd


class Detector(unittest.TestCase):
    def test_fresh_checkpoint(self):
        for j in (0, 1, 16, 17, 112):
            p = gd.expected(Path("example"), 34, 54.3944, j)
            self.assertTrue("54.3944" in p.name)
            self.assertEqual(p.suffix, ".npz" if 1 <= j <= 16 else ".json")

    def test_exact_replay(self):
        folder = Path("build/brain-compute/geometry-1214/extra")
        if not (folder / "n34-54.39-j16.npz").exists():
            self.skipTest("Needs archived hydrogen waves")
        e = 54.39
        p = gd.gp.fm.rb.ks.pool.pb.packets(folder, folder, 34, e, range(1, 17))
        dest = gd.ds.sw.LOCAL.parent / "beam"
        direct = gd.assemble(dest, 34, e, p)
        prior = gd.gp.fm.rb.ks.ab.orbital_shape.raw_target(34, e, dest)
        for a in (10, 20, 70, 100, 140):

            def values(run):
                return np.stack([z for v, z in gd.fa.readout.amplitudes(run, e, a)])

            np.testing.assert_allclose(
                values(direct), values(prior), atol=2e-8, rtol=0.0
            )
