"""Loss and hidden-influence predictions frozen before running the searches."""
import unittest
import numpy as np
from . import bancal, scope
from . import loss as l


class Loss(unittest.TestCase):
    def test_baseline_and_wrong_postselection(self):
        q = l.source(0, .90)
        np.testing.assert_allclose(q, .9*scope.cluster()+.1/16, atol=1e-14)
        expected = .90*(2+np.sqrt(2))*(.99**2+.99**3)
        table = l.erased(q, [.99]*4)
        self.assertAlmostEqual(l.score(table), expected)
        self.assertLess(expected, 6)
        # Discarding no-clicks would appear to restore a violation.
        picked = table[..., :2, :2, :2, :2]/.99**4
        self.assertGreater(l.score(picked), 6)

    def test_never_measure_both(self):
        q = l.source(.31)
        e = l.erased(q, [.91, .75, .75, .88])
        # A local simulation hides different joint loss behind identical triples.
        alt = l.guess(q, [.91, .75, .75, .88])
        for axis in (5, 6):
            np.testing.assert_allclose(e.sum(axis), alt.sum(axis), atol=1e-13)
        self.assertAlmostEqual(e[0, 0, 0, 0, :, 2, 2, :].sum(), 1/16)
        self.assertAlmostEqual(alt[0, 0, 0, 0, :, 2, 2, :].sum(), 0)
        self.assertLess(bancal.signal(alt)["maximum"], 1e-13)
        with self.assertRaises(ValueError):
            l.guess(q, [1, .7501, .75, 1])

    def test_independent_late_limits(self):
        for q, expected in [(l.source(0), 6/(4+2*np.sqrt(2))), (l.box(), .75)]:
            self.assertLess(bancal.signal(q)["maximum"], 1e-13)
            self.assertGreaterEqual(q.min(), -1e-15)
            m = l.line(q, "late")
            self.assertAlmostEqual(m["limit"], expected, places=7)
            self.assertLess(m["error"], 1e-7)

    def test_one_imperfect_station(self):
        for b in [.5, .51, .6, .75, .99, 1]:
            q = l.source(l.tilt(b))
            e = l.erased(q, [1, b, 1, 1])
            self.assertAlmostEqual(l.score(e, 1), 4+2*np.sqrt(1+(2*b-1)**2))
        q = l.source(l.tilt(.6))
        self.assertGreater(l.score(l.erased(q, [1, .6, 1, 1]), 1), 6)
        self.assertLess(l.score(l.erased(l.source(0), [1, .6, 1, 1]), 1), 6)
        self.assertGreaterEqual(l.line(q, "B")["limit"], .5-1e-8)
        self.assertLess(l.line(q, "B")["limit"], .6)

    def test_blind_source(self):
        q = l.source(0)
        never = l.erased(q, [0]*4)
        self.assertAlmostEqual(l.score(never, 1), 6)
        self.assertAlmostEqual(l.score(never), 0)
        self.assertAlmostEqual(l.score(.99*never+.01*l.erased(q, [1]*4), 1),
                               .99*6+.01*(4+2*np.sqrt(2)))
        for b in (-.1, 1.1, np.nan):
            with self.assertRaises(ValueError):
                l.erased(q, [1, b, 1, 1])
