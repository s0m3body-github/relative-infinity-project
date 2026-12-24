"""Conservation, broken symmetry and the unforced limit before any orbit transfer."""
import unittest
import numpy as np
from . import turn as t
from .. import release as r, combined as c


class Turn(unittest.TestCase):
    def test_inherited_spectra(self):
        for width in (0, 16, 32):
            lam, d, o = t.modes(64, width, "product", "old", c.ALPHA)
            for name, g in zip(r.SECTORS, (d, o)):
                base = r.bath(64, width, name, c.ALPHA)
                np.testing.assert_allclose(lam, base[0], atol=1.e-10, rtol=1.e-13)
                np.testing.assert_allclose(g, base[1], atol=1.e-11, rtol=1.e-13)

    def test_positive_even_transform(self):
        n = 32
        rho = t.density(n, 16, "sphere")
        self.assertAlmostEqual(rho.sum(), 1.)
        self.assertTrue(np.all(rho >= 0))
        x, y, z, _ = t.indices(n)
        np.testing.assert_allclose(t.profile(n, 16, "sphere", x, y, z),
                                   abs(np.fft.fftn(rho)[x, y, z])**2, atol=1.e-13)
        self.assertAlmostEqual(t.reference(16, "sphere", 32)[0],
                               t.reference(16, "sphere", 48)[1], places=12)

    def test_split_and_symmetric_doublet(self):
        n, a = 64, 2
        w = t.modes(n, 16, "product", "pair", c.ALPHA)
        for normal in ("axis", "face", "body"):
            pair = t.pair(w, normal)
            z = t.response(pair, n, a, r.MASSES[0])
            self.assertEqual(z["status"], "ok")
            for key, err in z["error"].items():
                self.assertLess(err, 1.e-10, key)
            if normal == "body":
                np.testing.assert_array_equal(pair[1], pair[2])
                self.assertLess(z["tilted_rest"]["change"], 1.e-12)
            else:
                self.assertGreater(z["tilted_rest"]["change"], 1.e-9)
            self.assertGreater(z["positive"]["without_cross"], 1.e-7)

    def test_adverse_mass_and_time(self):
        w = t.modes(64, 0, "product", "old", c.ALPHA)
        pair = t.pair(w, "axis")
        self.assertEqual(t.response(pair, 64, 2, 1.e4)["status"], "inertia")
        self.assertEqual(t.response(pair, 64, .5, r.MASSES[0])["status"], "field")
        self.assertEqual(t.response(pair, 64, 2, 1.001*max(sum(x) for x in pair[1:]))["status"], "step")

    def test_exact_release_and_reversal(self):
        n, a, mass = 32, 2, r.MASSES[0]
        w = t.modes(n, 16, "product", "old", c.ALPHA)
        paths = t.response(t.pair(w, "axis"), n, a, mass, paths=True)
        for j, sector in enumerate(r.SECTORS):
            old = r.evolve(r.bath(n, 16, sector, c.ALPHA), n, a, mass, history=True)
            np.testing.assert_allclose(paths["q"][:,j,j], old["path"], atol=1.e-11, rtol=0.)
        self.assertGreater(paths["positive"]["cycles"][0][1], 0.)
        self.assertLess(paths["negative"]["cycles"][0][1], 0.)
