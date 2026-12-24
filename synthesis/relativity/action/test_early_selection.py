import unittest

import numpy as np
from . import early_selection as es, tracks as t, shared


class Selection(unittest.TestCase):
    def test_spin_calibration_travels_with_the_orbit(self):
        shape = es.grid(4,5)
        I = lambda m: np.zeros_like(m)+1.426
        u = np.zeros((45,8))
        old,co = es.physical(shape,"alternate",I,u)
        explicit,old_co = es.physical(shape,"alternate",I,u,(es.e.e.NU,es.e.e.NUDOT))
        np.testing.assert_array_equal(co,old_co)
        np.testing.assert_array_equal(old["decay"],explicit["decay"])
        early,new_co = es.physical(shape,"alternate",I,u,es.ARCHIVE_SPIN)
        self.assertEqual(early["spin_calibration"],(46.517616625667093717,-5.6852471573866657505e-15))
        self.assertTrue(np.all(early["loss"] > old["loss"]))
        self.assertFalse(np.array_equal(new_co,co))
        self.assertFalse(np.array_equal(es.s.coefficients(early),es.s.coefficients(old)))
        # With the same frequency only the rotational energy loss changes.
        doubled,again = es.physical(shape,"alternate",I,u,(es.e.e.NU,2*es.e.e.NUDOT))
        np.testing.assert_array_equal(doubled["loss"],2*old["loss"])
        np.testing.assert_array_equal(again,co)

    def test_published_controls_and_no_later_calibration(self):
        shape = es.grid(4,5)
        self.assertEqual(len(shape["zeta"]),45)
        self.assertAlmostEqual(shape["zeta"][-3],.905)
        self.assertAlmostEqual(shape["phase"][22],np.deg2rad(168))
        self.assertAlmostEqual(shape["phase"][-3],np.deg2rad(172))
        I = lambda m: np.zeros_like(m)+1.426
        u = np.zeros((45,8))
        g = es.physical(shape,"alternate",I,u)
        q,r,v = es.arrivals(g,u,(13.85,0))
        np.testing.assert_array_equal(v[:,:8],u)
        self.assertAlmostEqual(q["projected"][0],2.2378078502108798)
        self.assertAlmostEqual(q["period"][0]/86400,0.18353783162593917)
        np.testing.assert_allclose(v[:,8],q["gamma"]-3587.209208010151)
        np.testing.assert_allclose(v[:,12],r+5293.803200736545)
        fitted = es.proposal(v)
        self.assertTrue(np.all(abs(fitted) <= 2*shared.ERROR[:8]))
        # The projection uses just the original six-year design.
        np.testing.assert_allclose(fitted,np.clip(t.calibrate(v,t.load()["main"])[:,:8],
                                                 -2*shared.ERROR[:8],2*shared.ERROR[:8]),atol=1e-8)
        rebuilt = es.physical(shape,"alternate",I,fitted)
        q,r,v = es.arrivals(rebuilt,fitted,(13.85,0))
        record = es.evaluate(q,r,v,42)
        self.assertEqual(len(record["visits"]["moving"]),4)
        self.assertEqual(len(record["later"]),7)
        self.assertEqual(len(record["earlier_z"]),12)

    def test_training_rank(self):
        values = np.array([4.,1.,3.,5.,8.,11.])
        self.assertEqual(es.pick(values,1),1)
        self.assertEqual(es.pick(values,2),2)
        with self.assertRaises(ValueError):
            es.pick(np.array([1.,np.nan]),1)
        with self.assertRaises(ValueError):
            es.reduce([])
