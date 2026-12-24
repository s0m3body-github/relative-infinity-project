"""An isotropic star must predict both spin effects with the same moment of inertia."""
import unittest
from . import spin


class Spin(unittest.TestCase):
    def test_isotropic_limit(self):
        for name in ("early","late","plain"):
            row = spin.interior(name,"count",1.338)
            ref = row["reference"]
            self.assertTrue(.5<ref<3.)
            a = spin.exchange(row,"stress",2048)
            self.assertLess(abs(a["inertia"]/ref-1),5e-6)
            self.assertLess(a["work"],1e-10)
            for k in ("bare","unloaded"):
                self.assertLess(spin.exchange(row,k,2048)["inertia"],a["inertia"])

    def test_common_mass_drives_observations(self):
        for name in ("early","late"):
            result = spin.run(name,"areal","stress","1024")
            self.assertLess(result["interpolation"],2.e-8)
            self.assertLess(result["mismatch"],5e-6)
            self.assertEqual(result["models"]["reference"]["count"],129)
            self.assertLess(result["models"]["alternate"]["nominal"]["drag"],0.)
            self.assertGreater(result["models"]["alternate"]["nominal"]["loss"],0.)
            self.assertEqual(result["models"]["reference"]["tight"],0)
