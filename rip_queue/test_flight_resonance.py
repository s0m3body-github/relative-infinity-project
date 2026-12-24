"""Is the short branch of 39072 close to the third half-wave?"""

import unittest
import numpy as np
from . import flight_resonance as fr


class Resonance(unittest.TestCase):
    def test_exact(self):
        energy = fr.energy(5.25 * (1 - 1 / 256), 0.375)
        self.assertAlmostEqual(energy, 54.39438272, places=7)
        k = energy / fr.ss.fs.ds.es.HARTREE - 0.375
        p = np.sqrt(2 * k + (k / fr.ss.fs.ds.es.C) ** 2)
        self.assertAlmostEqual(5.25 * (1 - 1 / 256) * p, 3 * np.pi)
        self.assertGreater(fr.energy(5.25 * (1 - 1 / 256 - 0.0001), 0.375), 54.4)
        self.assertGreater(fr.energy(5.25 * (1 - 1 / 256), 0.375), 54.39)
