"""Regression tests of the finite exchange and both archive conventions."""
import unittest
from . import test_link
from ..test_records import Delft, Pairs
from rip_queue.science import verdict, evidence

if __name__=="__main__":
    cases = unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromTestCase(c)
                               for c in (Delft,Pairs,test_link.Link))
    result = unittest.TextTestRunner(verbosity=2).run(cases)
    if not result.wasSuccessful():
        raise SystemExit(1)
    evidence("checks",dict(passed=result.testsRun))
    verdict("diagnostic")
