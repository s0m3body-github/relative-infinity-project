"""Run measurement protocol checks and one paired integration block."""
import unittest
from . import study, test_protocol
from rip_queue.science import evidence, verdict

if __name__=="__main__":
    if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(test_protocol)).wasSuccessful():
        raise AssertionError("bad protocol")
    a=study.run("5","tight","full","0")
    evidence("block",a)
    verdict("diagnostic")
