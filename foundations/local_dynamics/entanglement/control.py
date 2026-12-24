"""Reject changes to the archive counts and calibration controls."""
import unittest
from . import test_records, test_figure
from rip_queue.science import evidence, verdict

if __name__ == "__main__":
    result = unittest.TextTestRunner(verbosity=2).run(
        unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(module)
                           for module in (test_records,test_figure)))
    if not result.wasSuccessful():
        raise SystemExit(1)
    evidence("checks", dict(passed=result.testsRun))
    verdict("diagnostic")
