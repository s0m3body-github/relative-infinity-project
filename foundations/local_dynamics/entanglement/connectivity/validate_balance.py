"""Check both the recurrence and the insufficient calibration example."""
import unittest
from . import test_balance
from rip_queue.science import verdict, evidence

if __name__=="__main__":
    result = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromModule(test_balance))
    if not result.wasSuccessful():
        raise SystemExit(1)
    evidence("checks",dict(passed=result.testsRun))
    verdict("diagnostic")
