from unittest import TestCase
from . import fit
import numpy as np


class Fit(TestCase):
    def test_mode_change(self):
        cols = np.array(fit.spin(17,18),complex)
        x = fit.centres()
        g = ((2+np.exp(1j*(x[None,:]-x[:,None]))) /3)**17
        np.testing.assert_allclose(cols.conj().T@cols,g,atol=2e-13)
        self.assertAlmostEqual(abs(cols[0,8]),1.)
    def test_missing_dual(self):
        with self.assertRaises((ValueError,ArithmeticError)):
            fit.lower(17,1,6,[0]*68,[0]*36)
    def test_bad_kernel(self):
        with self.assertRaises((ValueError,ArithmeticError)):
            fit.count_upper(2,2,0,[[10**15]*5]*3)
    def test_five(self):
        for r,n in ((1,17),(2,34)):
            row = fit.search(r,"collective",0,True)
            self.assertEqual(row["n"],n)
            self.assertEqual(row["flags"],[])
