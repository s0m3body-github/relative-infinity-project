"""Tests of relative sign, link order, observability and the single-use reference."""
from math import sqrt
import unittest
import numpy as np
from simulator import observer_register as law
from simulator.observation import ReaderMemory
from . import phase


class Export(unittest.TestCase):
    def test_existing_link_order(self):
        for sign,norm in [(1,0),(-1,2)]:
            x,p = np.zeros(2),np.array([1.,-1.])
            z = np.array([[sign,0,0,0],[-1,0,0,0]],complex)
            law.interact(4,1,0,x,p,z,.5)
            self.assertAlmostEqual(abs(z[1,0])**2,norm)
            self.assertAlmostEqual(abs(z[0,0])**2,2-norm)
            np.testing.assert_equal(p,[1.,-1.])

    def test_only_local_modes(self):
        memory = ReaderMemory((1j/sqrt(2),1/sqrt(2)),(0j,0j))
        self.assertAlmostEqual(phase.read(memory),1.)
        with self.assertRaises(TypeError):
            phase.read((0,1))

    def test_quiet_and_departing(self):
        for n,energy in [(0,0.),(9,2.),(18,0.)]:
            data = phase.solve([n],0,128)
            self.assertAlmostEqual(data["shots"][0]["energy"],energy,places=8)
            self.assertLess(data["ideal_error"],1.e-8)

    def test_energy_exhausted(self):
        for n in (0,9):
            measurements = phase.solve([0,n,9],0,128)["shots"]
            self.assertAlmostEqual(measurements[1]["energy"],.5)
            self.assertAlmostEqual(measurements[2]["energy"],(1-(-1)**(n//9)/sqrt(2))**2/2)
