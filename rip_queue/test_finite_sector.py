"""One-sector substitutions retain every other incoming and outgoing field."""

import unittest
import numpy as np
from . import finite_sector as sect


class Sector(unittest.TestCase):
    def test_equal_energies_are_the_original_rule(self):
        old, _ = sect.fr.tj.joint.original()
        for n in (34, 36):
            waves = sect.fr.fa.pool.pb.packets(
                sect.st.h.LIVE, sect.st.h.EXTRA, n, 54.4, range(1, 17)
            )
            for i in [3, 11]:
                ref = sect.st.p.scatter(waves, *old[i])
                for j, w in waves.items():
                    z, rel = sect.phase(w, j, old[i], 54.4)
                    np.testing.assert_allclose(z, ref[0][j], rtol=0.0, atol=2.0e-10)
                    np.testing.assert_allclose(rel, ref[1][j], rtol=0.0, atol=2.0e-10)
