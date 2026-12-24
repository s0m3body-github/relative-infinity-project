"""A signed derivative at fixed charges, supports and empty-centre normalization."""
import unittest
from . import sharing_tangent as q


class Response(unittest.TestCase):
    def test_nonuniform_steps(self):
        samples = {f"XY_0_{n}_{c}":{"slope":1+3/n} for n in (8,64,256)
                   for c in ("base","long","fine")}
        row = q.reduce(samples,[])["series"]["XY_0"]
        self.assertAlmostEqual(row["limit"],1.)
        self.assertAlmostEqual(row["range_gap"],0.)

    def test_symmetric(self):
        v = q.trial("XX_0_8_base")
        self.assertAlmostEqual(v["difference"],0.,delta=1.e-10)

    def test_reference(self):
        v = q.trial("XY_0_8_fine")
        self.assertLess(abs(v["difference"]-.0472076868589244),1.e-7)

    def test_near(self):
        r = q.trial("XY_7_4_base")
        self.assertGreater(r["slope"],.096)
        self.assertLess(r["slope"],.099)
