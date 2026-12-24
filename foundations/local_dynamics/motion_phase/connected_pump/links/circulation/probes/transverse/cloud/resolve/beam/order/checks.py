"""Regression and continuation checks for an integer-winding intensity step."""
import unittest
from rip_queue.science import evidence, verdict
from . import test_order
from .. import test_beam
from ..series import test_series
from ... import test_resolution
from .... import test_cloud,test_detector


if __name__=="__main__":
    suite=unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(m) for m in
            (test_order,test_beam,test_series,test_resolution,test_cloud,test_detector))
    r=unittest.TextTestRunner(verbosity=2).run(suite)
    if not r.wasSuccessful():
        raise ArithmeticError("failed matched profile regression")
    evidence("checks",dict(tests=r.testsRun))
    verdict("pass")
