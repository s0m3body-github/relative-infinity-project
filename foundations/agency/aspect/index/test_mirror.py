"""Reduced run of the mirrored sides."""
import unittest
from foundations.agency.aspect.index import mirror


class MirrorTest(unittest.TestCase):
    def test_reduced_run(self):
        mirror.BURN,mirror.AFTER = 32,48
        for part in ("mirror:4.0:1","aligned:2.0:1","different:2.0:1","pairs:4.0:1"):
            out = mirror.run(part)
            self.assertTrue(all(0<=out[k]<=1 for k in ("free_side_at_last_silent_step","silenced_side_restored","after_silencing_both")))
            self.assertGreaterEqual(out["decided_at_release"],0.)


if __name__=="__main__":
    unittest.main()
