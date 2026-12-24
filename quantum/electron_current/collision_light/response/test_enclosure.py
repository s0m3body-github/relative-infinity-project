"""Independent checks for the optional Arb enclosure of the frozen scattering columns."""

import unittest
from math import cos, radians

from flint import arb, ctx
from .. import readout
from . import enclosure


class AngularEnclosure(unittest.TestCase):
    def test_same_complex_amplitude_in_every_spin_channel(self):
        run = readout.archive(readout.DATA / "nominal.json")
        with ctx.workprec(176):
            model = enclosure.Scattering(run, 100)
            for theta in (29, 45, 59.4, 62):
                node = model.amplitudes(arb(str(theta)) * arb.pi() / 180)
                standard = readout.amplitudes(run, 100, theta)
                for pair, (_, expected) in zip(node, standard, strict=True):
                    for z, w in zip(pair, expected, strict=True):
                        self.assertLess(abs(complex(z) - w), 4e-13)
                        self.assertLess(float(z.real.rad() + z.imag.rad()), 1e-20)

    def test_between_node_ratio_and_positive_denominator(self):
        run = readout.archive(readout.DATA / "nominal.json")
        with ctx.workprec(176):
            model = enclosure.Scattering(run, 100)
            bound = model.support(59, 61, 40)
        self.assertGreater(bound["excited_lower"], 0)
        self.assertGreater(bound["ratio_lower"], 17.2)
        for i in range(41):
            point = readout.intensities(run, 100, 59 + (i + 0.3) / 21)
            self.assertLessEqual(bound["ratio_lower"], point["ratio"])
            self.assertLessEqual(point["ratio"], bound["ratio_upper"])
