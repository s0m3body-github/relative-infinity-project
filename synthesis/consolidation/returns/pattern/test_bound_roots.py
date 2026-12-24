"""Regression for a tiny nonzero midpoint and out-of-cell root trials."""
import unittest
from unittest.mock import patch
import numpy as np
from . import moving_zeros as z


class Bounded(unittest.TestCase):
    def test_domain_and_flags(self):
        def f(p):
            self.assertTrue(.2<=p[0]<=.3 and -.02<=p[1]<=.02)
            return [p[0]-.24,p[1]]
        a = z.cell_solve(f,[.2,-.02],[.3,.02-5.e-17])
        np.testing.assert_allclose(a.x,[.24,0.],atol=1.e-9)
        b = z.cell_solve(lambda v:[v[0]-.5,v[1]],[.2,-.02],[.3,.02])
        self.assertGreater(np.linalg.norm(b.fun),.19)

    def test_old_cases(self):
        transmit = z.transmit
        def guarded(w,L,a,tol):
            self.assertLessEqual(max(abs(a.imag)),.410001)
            self.assertLessEqual(max(abs(a.real)),.660001)
            return transmit(w,L,a,tol)
        with patch.object(z,"transmit",guarded):
            for sep,j in (("11","3"),("12","8"),("12","0")):
                row = z.run(sep,j,"32")
                self.assertEqual(row["issues"],[])
                self.assertEqual(len(row["roots"]),row["winding"])
                if j=="0":
                    self.assertEqual(len(row["roots"]),3)
                    self.assertAlmostEqual(row["roots"][-1]["velocity"],.341435,places=5)
