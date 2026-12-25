"""Tests for reciprocal memory, storage and action."""
import unittest
from math import cosh, exp, sin, sinh
from . import physical_memory as p
from . import observer_register as r


class Matter(unittest.TestCase):
    def test_exact_last_proper_step(self):
        from math import nextafter
        last = nextafter(768.,0.)
        y = (0j,0j,0.,0.,0.,0.,0.,last,0.,0.,0.)
        blank = (0j,0.)
        z = p.step(y,768.-last,blank,blank,blank,2.,.01,1.)
        self.assertEqual(z[7],768.)

    def test_unloaded(self):
        from .reflector import local
        q,v,f = .02+.1j,-.05+.03j,.1-.03j
        dv,c,acc,_ = local(f,0.,q,v,2.,True)
        y = (q,v,0.,0.,0.,0.,0.,0.,0.,0.,0.)
        z = p.rate(y,f,1.,2.,0.,0.)
        self.assertAlmostEqual(z[0],v)
        self.assertAlmostEqual(z[1],dv)
        self.assertAlmostEqual(z[2],acc)
        self.assertAlmostEqual(z[9],abs(c)**2)
        self.assertAlmostEqual(z[10],abs(f+c)**2)

    def test_total_momentum(self):
        q,v,f = .04+.01j,-.02-.01j,.1+.03j
        y = (q,v,.03,.2,-.01,.04,.05,0.,0.,0.,0.)
        z = p.rate(y,f,1.,2.,.01,1.)
        a = p.totals(y,.01,1.)
        step = 1.e-6
        left,right = [p.totals(tuple(t+d*s for t,d in zip(y,z)),.01,1.) for s in (-step,step)]
        for i in (0,1):
            self.assertAlmostEqual((right[i]-left[i])/(2*step),0.,delta=5.e-9)
        self.assertGreater(a[2],0.)

    def test_bead_exchange(self):
        y = (0j,0j,.02,.1,-.01,0.,0.,0.,0.,0.,0.)
        z = p.rate(y,0j,1.,2.,.01,0.)
        self.assertGreater(z[2],0.)
        self.assertLess(z[4],0.)
        self.assertLess(z[3],0.)

    def test_no_light(self):
        y = (0j,0j,0.,0.,0.,0.,0.,0.,0.,0.,0.)
        z = p.rate(y,0j,1.,2.,.01,1.)
        self.assertEqual(z[7],1.)
        self.assertEqual(sum(abs(a) for a in z),1.)


class Record(unittest.TestCase):
    def test_polarization(self):
        self.assertEqual(r.stokes(1+0j,0j),(1.,0.,0.))
        x,y = r.rotate(1+0j,0j,.7)
        self.assertAlmostEqual(r.stokes(x,y)[1],sin(1.4))
        self.assertAlmostEqual(r.stokes(x,y)[2],0.)

    def test_unforced_storage(self):
        self.assertEqual(r.profile(1.2),(0.,0.))
        self.assertAlmostEqual(r.profile(0.)[0],1.)
        self.assertLess(r.profile(.1)[1],0.)

    def test_opposite_response(self):
        for d in (-1.,1.):
            a,b = r.conditional(1+0j,d*1j,.2)
            self.assertAlmostEqual(abs(a)**2+abs(b)**2,2.)

    def test_probe_energy_partition_changes_the_target(self):
        import numpy as np
        # A probe starting in a fixed output mode sees the barrier, or passes.
        for high in (0,1):
            x = np.array([-4.,0.])
            p = np.array([2.,0.])
            mass = np.array([2.,1.])
            z = np.zeros((2,4),dtype=complex)
            z[0,high] = 1.
            links = np.array([[3,0,1]])
            e0 = r.energy(x,p,mass,z,links)
            for _ in range(10*128):
                r.advance(x,p,mass,z,links,1./128)
            self.assertAlmostEqual(p[1],4.*high/3,delta=2.e-4)
            self.assertAlmostEqual(sum(p),2.,delta=1.e-10)
            self.assertAlmostEqual(r.energy(x,p,mass,z,links),e0,delta=2.e-4)

    def test_energized_blank_moves_the_record(self):
        import numpy as np
        x = np.array([0.,-2.])
        p = np.array([0.,1.])
        m = np.array([10.,1.])
        z = np.zeros((2,4),dtype=complex)
        z[0,1],z[1,0] = 1.,-1.
        links = np.array([[4,1,0]])
        for _ in range(4*64):
            r.advance(x,p,m,z,links,1./64)
        self.assertAlmostEqual(z[0,0],1.,places=10)
        self.assertAlmostEqual(z[1,1],1.,places=10)
