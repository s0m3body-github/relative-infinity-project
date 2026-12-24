"""Dense replay must include all measured controls and every simulated width."""

import unittest
from . import transit_audit as a


class Audit(unittest.TestCase):
    def test_order(self):
        labels = [v[:3] for v in a.tp.columns()]
        self.assertEqual(len(set(labels)), 826)
        checks = a.identities()
        self.assertEqual(set(labels[:570]), set(checks))
        self.assertEqual(len(checks), 570)
        self.assertFalse(any(t[0] in (0.05, 0.1) for t in labels))
        for t in a.tp.fs.spin_labels():
            self.assertIn(t[:3], checks)
