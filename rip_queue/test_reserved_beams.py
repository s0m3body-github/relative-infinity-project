import unittest
from . import hex_incident as hex


class ReservedBeams(unittest.TestCase):
    def test_requested_impact_energy_has_one_hydrogen_binding_energy_subtracted(self):
        for beam in (30.0, 40.0, 54.4):
            expected = 2 * beam / hex.HARTREE_EV
            deck = hex.parameters(2, "angular", beam)
            total = float(next(line.split()[1] for line in deck.splitlines() if line.startswith("E ")))
            self.assertAlmostEqual(total, expected - 1, places=10)
            rows = []
            for spin in (0, 1):
                for n, l, ell in ((1, 0, 2), (2, 0, 2), (2, 1, 1), (2, 1, 3)):
                    rows.append(f'INSERT OR REPLACE INTO "tmat" VALUES (1,0,0,{n},{l},0,2,{spin},{expected}, {ell},0.1,-0.2);')
            self.assertEqual(len(hex.read_tmat("\n".join(rows), 2, beam)), 8)
            with self.assertRaises(ValueError):
                hex.read_tmat("\n".join(rows), 2, beam + 1)
        self.assertEqual(hex.parameters(2, "angular"), hex.parameters(2, "angular", 54.4))
