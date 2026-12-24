"""Check the charge-parity selection rule without a rotating-wave approximation."""
import unittest
import numpy as np
from .trigger import packet_evolution, driven
from .loop import population


class Trigger(unittest.TestCase):
    def test_flip(self):
        t = np.arange(0,51,5)
        fixed = packet_evolution(4,"fixed",4.,5,t)
        self.assertLess(abs(fixed[:,2,:2]).max(),1e-12)
        for solve in (lambda j: packet_evolution(4,str(j),4.1,5,t),
                      lambda j: driven(j,4.1,t)):
            a,b = solve(0),solve(4)
            np.testing.assert_allclose(population(a),population(b),atol=1e-10)
            np.testing.assert_allclose(a[:,2,:2],-b[:,2,:2],atol=1e-10)
            self.assertGreater(abs(a[:,2,:2]).max(),.1)
        np.testing.assert_allclose(packet_evolution(4,"0",4.1,2.5,t),
                                   packet_evolution(4,"0",4.1,5,t),atol=2e-10)
