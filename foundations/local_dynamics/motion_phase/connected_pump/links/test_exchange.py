"""Test local updates before interpreting transport as measured drift."""
import unittest
import numpy as np


class Links(unittest.TestCase):
    def test_reverse_uses_common_observation_window(self):
        from . import exchange as e
        x=[.014,.02,.025,.026,.027]
        row=lambda y:dict(position=y)
        a,b=e.common_window(row(x+[.028]),row(x))
        self.assertEqual(a,b)
        self.assertNotEqual(a,e.p.trials.fitted(x+[.028]))
        with self.assertRaises(ValueError):
            e.common_window(row(x),row(x))

    def test_free_mass_and_speed(self):
        from . import exchange as e
        for x in (.12,.45,.85):
            t=e.angle("mass",x)
            k=.0005
            w=np.arccos(np.cos(t)**2-np.sin(t)**2*np.cos(2*k))
            self.assertAlmostEqual((2*t-w)/k**2,x,delta=2e-6)
            self.assertGreater(np.tan(e.angle("linear",x)),x)
            self.assertGreater(np.tan(e.angle("rational",x)),x)

    def test_cut_and_no_phase(self):
        from . import exchange as e
        for tag in ("forward","backward"):
            a=e.solve(tag,2.,2,12,6,.25,"mass","cut")
            np.testing.assert_allclose(a["crossing"],0.,atol=1e-10)
            self.assertLess(a["norm_error"],1e-10)
        z=[e.solve(tag,2.,2,12,6,.25,"mass","erase") for tag in ("forward","backward")]
        np.testing.assert_allclose(z[0]["position"],z[1]["position"],atol=1e-11)

    def test_mirror_and_drive(self):
        from . import exchange as e
        for rule in e.LAWS:
            a=e.solve("forward",2.,2,12,6,.2,rule,"intact")
            b=e.solve("backward",2.,2,12,6,.2,rule,"mirror")
            np.testing.assert_allclose(a["position"],-np.array(b["position"]),atol=1e-8)
            self.assertLess(a["norm_error"],1e-10)
            self.assertGreater(a["position"][0],.1)
            fixed=e.solve("fixed",2.,2,12,6,.2,rule,"intact")
            np.testing.assert_allclose(fixed["position"],0.,atol=1e-8)

    def test_clock_refinement(self):
        from . import exchange as e
        from .. import pump
        want=pump.propagate("forward",12,6,2048,2.,2)["position"]
        for law in e.LAWS:
            fine=e.solve("forward",2.,2,12,6,.025,law,"intact")
            np.testing.assert_allclose(fine["position"],want,atol=.005)
