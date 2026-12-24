"""Independent positive energy and matched-time force readouts."""
import unittest
from . import verify_time as v


class Confirmation(unittest.TestCase):
    def test_force(self):
        for style in ("step","pulse"):
            old = v.m.run("faces",32,2,style)
            new = v.station("faces",32,.5,style)
            for x,y in zip(old["trace"],new["trace"],strict=True):
                self.assertEqual(x["time"],y["time"])
                self.assertLess(float(v.np.max(abs(v.np.array(x["samples"])-y["samples"]))),1.e-10)

    def test_energy(self):
        for key in ("faces","middle"):
            for b in (4,5,7,8):
                sigma = float(v.t.step2(key))**.5
                q = v.positive(key,64,b,sigma)
                old = v.t.measure(key,64,b,sigma)
                for k in ("diagonal","off_diagonal"):
                    self.assertLess(abs(q[k]-old[k]),1.e-9)
