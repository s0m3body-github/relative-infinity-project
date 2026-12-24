"""Run one transfer experiment through the shared scheduler."""
import sys
import unittest
from rip_queue.science import evidence, verdict
from . import test_transfer


def main(name):
    if name=="molecule":
        from .molecule import analyze
        checks = test_transfer.MolecularTest
    elif name=="neutron":
        from .neutron import analyze
        checks = test_transfer.NeutronTest
    else:
        raise ValueError(name)
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(checks)
    if not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful():
        raise AssertionError(name)
    evidence(name,analyze())
    verdict("diagnostic")


if __name__=="__main__":
    main(sys.argv[1])
