"""Validate the full drive before interpreting a change of joint phase."""
import unittest
from . import test_trigger
from rip_queue.science import verdict, evidence

if __name__ == "__main__":
    result = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromModule(test_trigger))
    if not result.wasSuccessful():
        raise SystemExit(1)
    evidence("checks", dict(passed=result.testsRun))
    verdict("diagnostic")
