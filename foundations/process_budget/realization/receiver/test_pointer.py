from unittest import TestCase
import numpy as np
from math import pi
from . import manufacture as m, pointer as p, clock


class Pointer(TestCase):
    def test_isometry(self):
        for size,r in ((3,1),(3,2),(5,1),(5,2)):
            chip = m.make(size,r)
            self.assertLess(chip.audit["design"],1e-8)
            self.assertLess(chip.audit["mesh"],1e-10)
            self.assertLess(chip.arrival,360)
            self.assertEqual(len(chip.route),67)
            self.assertLessEqual(np.abs(np.diff(chip.route,axis=0)).max(),1)
            self.assertEqual(set(chip.route[-1]),set(chip.stations))

    def test_local_input(self):
        u = p.prepare(105)
        v = p.prepare(117)
        np.testing.assert_allclose(abs(u),abs(v),atol=1e-14)
        a = p.collect(u)
        np.testing.assert_allclose(abs(a),[np.sqrt(2/3),np.sqrt(1/3),0.],atol=1e-14)

    def test_shift(self):
        chip = m.make(3,1)
        vec = np.zeros((chip.n+1,len(chip.route[-1])),complex)
        for k in (0,1,7,chip.n):
            vec.fill(0.)
            vec[k,0] = 1
            q = p.capture(vec,chip.n)
            self.assertAlmostEqual(q[0,k],1)
            np.testing.assert_allclose(p.capture(q,chip.n,inverse=True),vec,atol=2e-14)
        self.assertLess(abs(p.capture(vec,chip.n,law="boson")[0,chip.n]),.5)
        with self.assertRaises(ValueError):
            p.capture(vec,chip.n,law="read-count")

    def test_erase(self):
        chip = m.make(5,2)
        u = p.prepare(112)
        for label in ("off","partial","keep","undo"):
            row = p.trial(chip,u,label)
            self.assertAlmostEqual(row["overlap"],row["prediction"],places=10)
            self.assertAlmostEqual(sum(row["positions"]),1.)
            self.assertAlmostEqual(sum(row["retained"]),float(label=="keep")+
                                   .5*(label=="partial"))
            if label=="keep":
                self.assertLess(row["overlap"],.7)
            else:
                self.assertGreater(row["overlap"],.99 if label!="partial" else .5)

    def test_clock(self):
        for t in (0,360,600,1200):
            q = clock.benchmark(t)
            self.assertLess(q["amplitude"],1e-9)
            self.assertLess(q["energy"],1e-9)
        self.assertLess(clock.outside(600,265),1e-10)
        self.assertGreater(clock.outside(0,265),.99)
        self.assertLess(clock.bound(),1)
