"""Check the real link operator and the full material couplings before comparison."""
import unittest
from rip_queue.science import evidence,verdict

if __name__=="__main__":
    names = [__package__+"."+k for k in ("test_modes","test_witness","test_extended")]
    tests = unittest.defaultTestLoader.loadTestsFromNames(names)
    result = unittest.TextTestRunner(verbosity=2).run(tests)
    evidence("summary",dict(ok=result.wasSuccessful(),tests=result.testsRun))
    verdict("diagnostic" if result.wasSuccessful() else "gap")
