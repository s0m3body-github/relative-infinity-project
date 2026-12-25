from unittest import TestCase
from math import sqrt
from . import writer_window as w


class Window(TestCase):
    def test_derivative_sign_and_scale(self):
        for j in (20,40,60,80):
            z = w.derivative(j)
            self.assertGreater(z["formula"],0)
            self.assertGreater(z["formula"],z["lower"])
            self.assertLess(z["error"],1.e-7)

    def test_message_duplicates_and_boundaries(self):
        self.assertEqual(w.messages(0,10*w.U,10*w.U)["count"],1)
        self.assertEqual(w.messages(35,10*w.U,10*w.U)["count"],1)
        self.assertGreaterEqual(w.messages(36,10*w.U,10*w.U)["count"],2)
        with self.assertRaises(ValueError):
            w.messages(108,1*w.U,30*w.U)

    def test_scattering(self):
        z = w.mirror(1,2)
        self.assertEqual(z["states"],z["ones"]+1)
        self.assertFalse(z["flags"])

    def test_alternative_observers(self):
        self.assertEqual(w.phase_output(0,1/18),1)
        self.assertEqual(w.phase_output(9,1/18),0)
        self.assertEqual(w.tick_output(3,.5),1)
        self.assertEqual(w.tick_output(1,1/(2*sqrt(2))),0)
