"""Run the spatial controls separately before scheduling the complete study."""
import unittest
from rip_queue.science import evidence,verdict

if __name__=="__main__":
    tests = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_spatial")
    result = unittest.TextTestRunner(verbosity=2).run(tests)
    evidence("summary",dict(ok=result.wasSuccessful(),tests=result.testsRun))
    verdict("diagnostic" if result.wasSuccessful() else "gap")
