"""Before eliminating the material field, test its signed work."""
import unittest
from . import tensor


class Tensor(unittest.TestCase):
    def test_return(self):
        for sector in ("diagonal","shear"):
            z = tensor.run_tensor(16,0,sector,2)
            self.assertLess(z["path_error"],1.e-10)
            self.assertLess(z["constraint"],1.e-10)
            self.assertLess(z["calibration"],1.e-10)
            for x in z["adverse"].values():
                self.assertGreater(abs(x),1.e-9)
