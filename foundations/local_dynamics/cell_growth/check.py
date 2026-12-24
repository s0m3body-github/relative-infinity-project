"""Lightweight scheduled tests with counted checks and captured failures."""
import sys
import unittest
from rip_queue.science import evidence,verdict

def run(name):
    suite=unittest.defaultTestLoader.loadTestsFromName(name)
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    if not result.wasSuccessful() or not result.testsRun or result.skipped:
        raise ArithmeticError("failed control "+name)
    evidence("checks",dict(module=name,tests=result.testsRun))
    verdict("pass")

if __name__=="__main__":
    run(sys.argv[1])
