"""The project measurements keep their original selection and extractions."""

import unittest
import numpy as np
from . import packet_study as st


class Controls(unittest.TestCase):
    def test_outer_edges(self):
        from . import packet_figures as pf

        tables = pf.envelopes()
        for energy in ("16.5", "30"):
            for r, t in zip(st.p.ds.rows()[energy], tables[energy], strict=True):
                self.assertEqual(t["priority"], r["priority"])
                self.assertLess(t["lower"], r["lower"])
                self.assertGreater(t["upper"], r["upper"])
        self.assertAlmostEqual(tables["30"][-1]["upper"], 0.013734747118870495)
        self.assertAlmostEqual(
            tables["16.5"][6]["lower"], 0.7998951512009963 - 4 / 1274.5
        )

    def test_spin_both_147_eV_preparations(self):
        from . import packet_spin as ps

        m = st.p.ds.sw.Model(st.h.LIVE)
        for key in ("36-147", "34-57"):
            n, e, _, _ = m.beams[key]
            waves = st.p.fa.pool.pb.packets(
                st.h.LIVE, st.h.EXTRA, n, e, st.p.fa.pool.WIDE
            )
            for coupled, scatter in [(False, st.pr.scatter), (True, st.donor.scatter)]:
                delta, rel = scatter(waves, 97, 35, 3.0)
                expected = st.p.fa.pair(m, key, waves, delta, rel)
                actual = ps.pairs(
                    m, key, waves, np.array([[97, 35, 3.0, 0.0]]), coupled
                )
                np.testing.assert_allclose(actual[0], expected, atol=1.0e-10, rtol=0.0)
