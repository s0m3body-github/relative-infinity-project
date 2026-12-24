"""Direct actuator, contact, geometric symmetry and numerical tolerance tests."""
import unittest
from rip_queue.science import evidence,verdict

if __name__=="__main__":
    names = [__package__+"."+k for k in ("test_smooth","test_real")]
    suite = unittest.defaultTestLoader.loadTestsFromNames(names)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    evidence("summary",dict(ok=result.wasSuccessful(),tests=result.testsRun))
    verdict("diagnostic" if result.wasSuccessful() else "gap")
