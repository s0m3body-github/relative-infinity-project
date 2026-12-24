"""Numerical transfer regression checks inside a queued worker."""
import unittest
from . import test_transfer
from rip_queue.science import verdict, evidence

if __name__=="__main__":
    result = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromModule(test_transfer))
    if not result.wasSuccessful():
        raise SystemExit(1)
    evidence("checks",dict(passed=result.testsRun))
    verdict("diagnostic")
