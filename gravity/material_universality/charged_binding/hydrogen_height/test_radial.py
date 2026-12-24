"""Independent finite-box hydrogen wavefunctions for the contact-density derivative."""

import unittest

from .response import hyperfine_interval


class ContactResponse(unittest.TestCase):
    def test_wavefunction_at_origin_converges(self):
        from .radial_check import log_density_derivative

        for b in (2, 4, 8):
            exact = float(hyperfine_interval(b)[0])
            errors = [
                abs(log_density_derivative(b, step) - exact)
                for step in (0.04, 0.02, 0.01)
            ]
            self.assertLess(errors[-1], 1e-4)
            self.assertLess(errors[-1], errors[0] / 8)
