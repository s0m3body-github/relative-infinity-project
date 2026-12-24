"""The adverse free-brightness fits must stay in the comparison above one Sun."""
import json
import unittest
from .. import brown as r
from . import sensor as d


class Optics(unittest.TestCase):
    def test_compare_orbital_and_mass_forms_on_both_sides_of_one_sun(self):
        for state in ([.277,.52,.0371,.0142,84.4],[.4,.6,.04,.014,85.],
                      [.5775745546123736,.7126052913551592,.04242953366356445,
                       .016223491771853584,85.55399216466091]):
            if sum(state[:2])>1:
                with self.assertRaisesRegex(ValueError,"cube root domain"):
                    r.enclose(state,0,r.F(0))
            self.assertEqual(json.loads(json.dumps(d.evaluation(state)))["state"],state)
            for spin in (0,1):
                form = d.orbital(state,spin)
                check = r.detail(state,spin,"common")
                for name in ("reference","k1"):
                    self.assertLess(float(form[name].high-form[name].low),1.e-10)
                    self.assertAlmostEqual(float(form[name].low),check[name],places=9)
                    if sum(state[:2])<1:
                        self.assertTrue(form[name].overlaps(r.enclose(state,spin,r.F(0))[name]))
        self.assertFalse(d.evaluation(state)["optical"])
        self.assertFalse(d.evaluation(state)["zero_pass"])
