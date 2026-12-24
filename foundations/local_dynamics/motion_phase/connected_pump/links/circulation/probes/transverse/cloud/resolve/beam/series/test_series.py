import unittest


class Control(unittest.TestCase):
    def test_published_settings(self):
        from ...paired import config
        from .measurement import CASES
        from ..analysis import spreads
        self.assertEqual(len(CASES),11)
        for d,(l,_) in CASES.items():
            nominal=config(d,l)
            for label,factor in (("slow-3",.97),("slow+3",1.03)):
                actual=config(d,label)
                self.assertEqual(actual,dict(nominal,l=nominal["l"]*factor))
        self.assertEqual(config("sliding","slow+3")["s"],0)
        self.assertAlmostEqual(config("sliding","slow+3")["l"],41.2)
        self.assertEqual(set(spreads([-3,0,3])),{"nominal","thin_tails","broad"})
        self.assertEqual(spreads([-3,0,3])["broad"],{-3:.25,0:.5,3:.25})

    def test_original_passes_remain_visible(self):
        from .measurement import reference
        for law in ("local","wave"):
            r=reference()["equal/"+law]
            self.assertEqual(len(r["rows"]),11)
            self.assertEqual(r["missed"],[])
            self.assertGreater(r["rows"]["forward"]["fit"]["signed"],0.)
            self.assertGreater(r["rows"]["sliding"]["fit"]["signed"],0.)
