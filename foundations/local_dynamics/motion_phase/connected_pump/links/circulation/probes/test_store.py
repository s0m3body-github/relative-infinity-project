"""A return quadrature can be tagged. A pure phase tag cannot act on an empty rail."""
import unittest
import numpy as np


class Store(unittest.TestCase):
    def test_idle_rail_and_reciprocity(self):
        from . import store as s
        z = s.start(.5,.1,s.maps.grid("pilot"),(30.,30.),0.)
        x = z["wave"].copy()
        s.couple(z,s.THETA)
        self.assertAlmostEqual(np.linalg.norm(z["dark"])**2,np.sin(s.THETA)**2)
        s.couple(z,-s.THETA)
        np.testing.assert_allclose(z["wave"],x,atol=1.e-14)
        self.assertLess(np.linalg.norm(z["oldB"]),1.e-13)

    def test_matching_and_energy_ledger(self):
        from . import store as s
        cfg = dict(n=12,r=8,keep=32,per=768,limit=.16)
        bare = s.run(.5,.1,"bare",cfg)
        check = s.maps.run(.5,5,.1,1,0.,cfg)
        for label in ("wave","local"):
            self.assertAlmostEqual(bare[label]["image"],check["last"][label]["camera"],places=7)
            self.assertAlmostEqual(bare[label]["stored"],0.)
        a,b = [s.run(.5,.1,k,cfg) for k in ("store","flip")]
        for m in ("wave","local"):
            self.assertLess(a[m]["norm_error"],1.e-8)
            self.assertLess(a[m]["hold_energy_error"],1.e-7 if m=="local" else .01)
            self.assertGreater(abs(a[m]["first_return"]-b[m]["first_return"]),1.e-6)
            self.assertLess(abs(a[m]["pulse_impulse"]),1.e-8)

    def test_store_free_solution(self):
        from . import store as s
        x = np.arange(6).reshape(2,3).astype(complex)+.4j
        y = 2*x-.7
        a,b = x.copy(),y.copy()
        for i in range(14):
            a,b = b,a-2j*.07*b
        u,v = s.idle(x,y,.07,14)
        np.testing.assert_allclose(u,a,atol=1.e-12)
        np.testing.assert_allclose(v,b,atol=1.e-12)

    def test_exact_impulse_and_local_work(self):
        from . import store as s
        cfg = dict(n=12,r=8,keep=16,per=1024,limit=.24)
        for arm in ("noise2","store"):
            result = s.run(.5,.1,arm,cfg)
            for m in ("wave","local"):
                self.assertLess(abs(result[m]["impulse_residual"]),1.e-8)
            self.assertLess(abs(result["local"]["energy_residual"]),1.e-8)
