"""Direct checks of the isolated and fixed-calibration force histories."""
import unittest
from rip_queue.science import evidence,verdict
from .test_pulse import Propagation

if __name__=="__main__":
    tests = unittest.defaultTestLoader.loadTestsFromTestCase(Propagation)
    z = unittest.TextTestRunner(verbosity=2).run(tests)
    evidence("summary",dict(ok=z.wasSuccessful(),tests=z.testsRun))
    verdict("diagnostic" if z.wasSuccessful() else "gap")
