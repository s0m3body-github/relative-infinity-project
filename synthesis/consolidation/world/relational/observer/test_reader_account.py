"""An account must compare actual inputs and actual outputs on the same step."""
from unittest import TestCase
from . import reader_replay as corrected


class LedgerTest(TestCase):
    def test_compare_enclosure_and_unresolved_list(self):
        from . import lifetime
        self.assertEqual(lifetime.check(0)["flags"],[])

    def test_receipt(self):
        row = dict(start=[0.,0.],source=[0.,0.],remaining=[0.,0.],
                   exported=[0.,1.],collected=[1.,0.])
        self.assertEqual(corrected.balance(row,[1.,1.]),0.)
        self.assertEqual(corrected.balance(row,[0.,1.]),1.)

    def test_archived_review(self):
        rows = corrected.load_packets()
        self.assertEqual(set(rows),set(corrected.PARTS))
        self.assertEqual([p for p in sorted(rows) if rows[p]["flags"]],["loop-0","loop-18"])
        report = corrected.review(rows)
        self.assertEqual(report["flags"],[])
        self.assertLess(report["balance"],1.e-7)
        self.assertGreater(report["ideal"],1.e-7)
