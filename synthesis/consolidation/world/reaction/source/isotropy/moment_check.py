"""Test the extended angular readout before the grid comparison."""
import unittest
from rip_queue.science import evidence,verdict

if __name__=="__main__":
    tests = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_higher")
    result = unittest.TextTestRunner(verbosity=2).run(tests)
    evidence("summary",dict(ok=result.wasSuccessful(),tests=result.testsRun))
    verdict("diagnostic" if result.wasSuccessful() else "gap")
