import unittest

import numpy as np
from .trace import counts, split, match_blocks, persistent


class TraceChecks(unittest.TestCase):
    def test_return_and_late_crossing(self):
        x = np.array([[0,4,-2,0,0],[0,-4,0,3,0],[0,4,-4,0,0],
                      [0,0,0,4,0],[0,4,3,1,1],[0,4,0,np.nan,np.nan]])
        all_events,retained = persistent(x,3)
        np.testing.assert_array_equal(all_events,[1,1,1,0,1,0])
        np.testing.assert_array_equal(retained,[1,0,0,0,1,0])

    def test_missing_run_and_relabelled_person(self):
        x,y = ((0,8),(1,12)), ((1,8),(0,12))
        self.assertEqual(match_blocks({(4,1):x,(4,4):y},{(8,2):y,(8,1):x}),
                         {(4,1):(8,1),(4,4):(8,2)})
        with self.assertRaises(ValueError):
            match_blocks({(4,1):x,(4,4):x},{(8,1):x,(8,2):x})
        with self.assertRaises(ValueError):
            match_blocks({(4,1):x,(4,4):y},{(8,1):x,(9,1):y})

    def test_trial_reset_and_skip(self):
        z = np.array([[1.5, 1.49, 1.49, 2.5], [2.7, 1.49, 1.49, 1.49]])
        np.testing.assert_array_equal(counts(z,3),[2,1])
        np.testing.assert_array_equal(counts(np.array([[1.5,1.5,1.5]]),1),[3])

    def test_purge_unpaired_and_touching(self):
        table = np.array([[1,4,1,1,0,8,2,0,8],[1,4,1,2,0,8,2,20,28],
                          [1,4,1,3,1,8,3,20,28],[2,5,1,1,0,8,2,8,16],
                          [2,5,1,2,0,8,5,10,15],[3,6,1,1,0,8,3,22,25],
                          [3,6,1,2,0,8,1,2,7],[4,7,1,1,0,8,1,2,7],
                          [4,7,1,2,0,8,5,10,15]])
        pairs = np.array([[0,1],[3,4],[5,6],[7,8]])
        train,test = split(table,pairs,1)
        np.testing.assert_array_equal(np.flatnonzero(train),[3])
        np.testing.assert_array_equal(np.flatnonzero(test),[0])
