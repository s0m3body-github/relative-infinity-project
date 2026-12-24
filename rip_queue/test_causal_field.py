"""The finite readout must reduce to the archived angular detector for a steady drive."""

import unittest
import numpy as np
from . import causal_field as cf


class Field(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model = cf.st.p.ds.sw.Model(cf.st.h.LIVE)
        cls.d = cf.st.detector(cls.model, "34-54.4")
        cls.cat = {
            i: (g, args)
            for k, t in cf.snap.original().items()
            for i, w, g, args in t["events"]
        }

    def test_equal_weight_factorization(self):
        q = cf.cp.port(np.array([1.0]), np.array([[0.3j, 0.7]]), [0.25, 0.1], 2.0, 2)
        g, _ = cf.cp.record(q.A, q.f, 9.5)
        v = cf.factor(g)
        np.testing.assert_allclose(v @ v.conj().T / v.shape[1], g, atol=2.0e-12)
        np.testing.assert_allclose(v[0], 1.0, atol=1.0e-14)

    def test_stationary_and_pulse(self):
        d = self.d
        r = cf.Reader(d.packets, d, third=True)
        for i in [68177, 42911, 26244, 25579]:
            g, args = self.cat[i]
            event = cf.Event(d.packets, g, args)
            z, rel = cf.fr.scatter(d.packets, (g, args))
            for j, a in z.items():
                np.testing.assert_allclose(event.dc[j], a, rtol=0.0, atol=3.0e-10)
            y, third = r.counts(event.dc)
            np.testing.assert_allclose(y, d.counts(z, rel), atol=1.0e-9, rtol=0.0)
            np.testing.assert_allclose(
                third,
                cf.fr.fa.ar.third_shell(34, d.packets, z)["prediction"],
                atol=1.0e-9,
                rtol=0.0,
            )
            pulse, t = event.pulse(0.02)
            self.assertLess(t["defect"], 1.0e-8)
            self.assertGreater(t["max_storage"], 0.0)
            pred, _ = r.counts(pulse)
            direct = sum(
                d.counts({j: a[h : h + 1] for j, a in pulse.items()}, rel)
                for h in range(len(pulse[1]))
            ) / len(pulse[1])
            np.testing.assert_allclose(pred, direct, atol=1.0e-9, rtol=0.0)
