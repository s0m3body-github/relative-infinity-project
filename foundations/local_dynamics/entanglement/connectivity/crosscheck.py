"""Execute shape and detector diagnostic regressions."""
import unittest
from . import test_shape, test_molecular
from rip_queue.science import verdict, evidence

if __name__=="__main__":
    suite = unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(x)
                               for x in (test_shape,test_molecular))
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    if not result.wasSuccessful():
        raise SystemExit(1)
    evidence("checks",dict(passed=result.testsRun))
    verdict("diagnostic")
