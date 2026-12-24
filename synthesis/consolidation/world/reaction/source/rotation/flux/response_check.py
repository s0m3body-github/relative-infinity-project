"""Reconcile saved volume histories with the compact response."""
import unittest
from rip_queue.science import evidence, verdict
from .test_response import Torque

if __name__=="__main__":
    tests = unittest.defaultTestLoader.loadTestsFromTestCase(Torque)
    z = unittest.TextTestRunner(verbosity=2).run(tests)
    evidence("summary",dict(ok=z.wasSuccessful(),tests=z.testsRun))
    verdict("diagnostic" if z.wasSuccessful() else "gap")
