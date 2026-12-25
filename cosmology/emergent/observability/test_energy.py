import json
import unittest
import numpy as np
from . import energy as q


class Controls(unittest.TestCase):
    def test_projected_momentum(self):
        for tag in ("balanced","both"):
            a = q.r.decode(json.loads((q.ROOT/"turn_checkpoint_8.json").read_bytes())["state"])
            b = q.r.copy(a)
            q.change(b,tag,8)
            self.assertGreater(q.r.error(a,b),0.)
            np.testing.assert_array_equal(a.z,b.z)
            np.testing.assert_array_equal(a.h,b.h)
            for k in ("E","P"):
                self.assertAlmostEqual(q.r.account(a,8)[k],q.r.account(b,8)[k],10)
            q.change(b,tag,8)
            self.assertLess(q.r.error(a,b),1.e-13)

    def test_work(self):
        a = q.r.p.launch("AB","off",192,8,.03)
        q.r.step(a,8,7)
        w = q.work(a,8,7/8)
        f = q.flux.fields(a,8)
        self.assertAlmostEqual(w[0]+w[1],f[7].sum()/8,12)
        self.assertGreater(w[1],0.)
        # Difference at fixed material and binding state with the prescribed rate.
        b = q.r.copy(a)
        def shifted(sign):
            b.h[1] = a.h[1]+sign*1.e-4*a.v[1]
            return q.r.account(b,8)["E"]
        self.assertAlmostEqual((shifted(1)-shifted(-1))/2.e-4,sum(w[:2]),9)

    def test_probe_weight(self):
        a = q.r.p.launch("AB","off",192,8,.05)
        q.check_probe(a,8)
        self.assertLess(abs(q.spectral(a,8)[0]-q.r.account(a,8)["E"]),1.e-5)

    def test_threshold(self):
        self.assertIsNone(q.first([0.,.01]))
        self.assertEqual(q.first([0.,-.011,.008]),1)
        self.assertEqual(q.span({"A":1.,"C":5.,"D":4.})["radius"],2.)

    def test_old_six(self):
        rows = q.archive("flux")
        for n in (8,16,32):
            for k in (200,300,500):
                v = rows[f"AB_off_192_{k}_{n}_4"]
                self.assertEqual(v["fractional"]>.01,k!=200)
        original = q.archive("reverse")["AB_light_192_500_32"]["branches"]
        values = {k:original[k]["arrival"] for k in q.TAGS}
        self.assertAlmostEqual(q.span(values)["radius"],29.88561,5)
