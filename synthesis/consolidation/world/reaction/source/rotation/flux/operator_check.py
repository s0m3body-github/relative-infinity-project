"""Small independent checks before the material runs."""
import unittest
from rip_queue.science import evidence, verdict
from .test_flux import Flux

if __name__=="__main__":
    tests = ("test_operator","test_direction","test_links","test_conservation")
    z = unittest.TextTestRunner(verbosity=2).run(unittest.TestSuite(Flux(k) for k in tests))
    evidence("summary",dict(ok=z.wasSuccessful(),tests=z.testsRun,checks=tests))
    verdict("diagnostic" if z.wasSuccessful() else "gap")
