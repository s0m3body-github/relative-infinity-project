"""Try to break the proposed contact rule before scoring a new implementation."""
from fractions import Fraction as F
import math
import unittest

from gravity.compact_binary.strong_fall.moving_shell.stress import exchange
from .. import brown as r
from . import source as s


class TidalSource(unittest.TestCase):
    def test_inherited_discrepancy_without_changing_the_star(self):
        old = r.c.survey()["prior_prompt_witness"]
        self.assertEqual((old["masses"], old["spin"], old["share"]), ([.277, .52], 0, .25))
        self.assertGreater(old["rate"], r.band()[1])
        new = s.circular(r.P, old["masses"], old["radii"], 0)
        self.assertEqual(new["weights"][0], .75)
        self.assertGreater(min(new["seconds"]), 0)
        self.assertAlmostEqual(new["fixed"], old["rate"], places=10)
        self.assertAlmostEqual(new["tidal"], old["reference"], places=10)
        self.assertTrue(r.band()[0] < new["tidal"] < r.band()[1])
        central = s.circular(r.P, [.247, .49], old["radii"], 0)
        self.assertGreater(central["tidal"], r.band()[1])

    def test_axis_is_a_local_tensor_not_a_vector_or_the_drive(self):
        # A trace shift and reversal of the separation leave the same axial bearing.
        for x, y in ((3, 4), (-3, -4)):
            self.assertEqual(s.axis(x*x+31, x*y, y*y+31), (F(-7,25), F(24,25)))
        with self.assertRaises(ValueError):
            s.axis(3, 0, 3)
        a = (F(3,5), F(4,5))
        v = (F(-2), F(7), F(3))
        self.assertEqual(s.encode(s.decode(v, a), a), v)
        self.assertEqual(s.norm2(s.decode(v, a)), s.norm2(v))
        self.assertEqual(exchange.mean_flux(s.matrix(v)), 2*s.norm2(v)/5)

    def test_impulse_emerges_once_even_after_the_current_switches_off(self):
        # A physical 45-degree change exchanges the two spin-two components.
        taps = (F(3,4), F(0), F(1,8), F(1,8))
        out = s.history(taps, [((1,0,0), (1,0)), (s.ZERO, (1,0)),
                               (s.ZERO, (0,1)), (s.ZERO, (-1,0))])
        self.assertEqual([x["near"] for x in out],
                         [(F(3,4),0,0), s.ZERO, (0,F(1,8),0), (F(-1,8),0,0)])
        self.assertEqual(out[-1]["energy"], 0)
        self.assertEqual(sum(x["flux"] for x in out), sum(x["work"] for x in out))

    def test_changing_coordinates_alone_does_not_change_the_output(self):
        taps = (F(3,4), F(0), F(1,4))
        seq = [((F(1),F(-2),F(n)), (F(3,5),F(4,5))) for n in range(7)]
        basis = [(F(0),F(-1)) if n%2 else (F(5,13), F(12,13)) for n in range(7)]
        tilted = [(s.encode(q, b), s.encode((*a,0), b)[:2])
                  for (q,a), b in zip(seq, basis, strict=True)]
        for v, w, b in zip(s.history(taps, seq), s.history(taps, tilted), basis, strict=True):
            for key in ("work", "flux", "energy"):
                self.assertEqual(v[key], w[key])
            for key in ("near", "far"):
                self.assertEqual(s.encode(v[key], b), w[key])

    def test_unsteady_carrier_and_wrong_axis_do_not_copy_the_prompt_power(self):
        taps = (F(3,4), F(1,4))
        # Steady strain in its own frame, alternating physical axes at fixed drive.
        a = [((1,0,0), (1,0)), ((-1,0,0), (-1,0))]*2
        b = [(v, (1,0)) for v, _ in a]
        c = [(s.ZERO if j%2 else v, axis) for j,(v,axis) in enumerate(a)]
        self.assertEqual(s.history(taps, a)[-1]["flux"], 1)
        self.assertEqual(s.history(taps, b)[-1]["flux"], F(1,4))
        self.assertGreater(s.history(taps, c)[-1]["flux"], 0)
        with self.assertRaises(ValueError):
            s.history(taps, [((1,0,0), (1,1))])

    def test_circular_delay_and_inertia_controls(self):
        for spin in (0., .95, 1.):
            for profile in r.b.MATERIAL.values():
                masses, radii = [.277, .52], [r.EC.R1, r.EC.R2]
                z = s.circular(r.P, masses, radii, spin, profile)
                ref = r.c.survey_point(r.P, masses, radii, spin, .25, "rms", profile)
                self.assertAlmostEqual(z["fixed"], ref["rate"], places=10)
                self.assertAlmostEqual(z["tidal"], ref["reference"], places=10)
                self.assertAlmostEqual(z["tidal_power"], 1, places=13)
                self.assertTrue(math.isfinite(z["fixed"]))
                self.assertGreater(abs(z["reversed"] - z["tidal"]), .01)
