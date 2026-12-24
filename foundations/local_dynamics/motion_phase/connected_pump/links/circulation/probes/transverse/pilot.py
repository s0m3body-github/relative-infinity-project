"""Check the two dimensional cell and estimate the worker budget."""
import sys
import time
import unittest
from rip_queue.science import evidence, verdict
from . import test_diagonal, model


def checks():
    suite=unittest.defaultTestLoader.loadTestsFromModule(test_diagonal)
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise AssertionError("transverse calibration")


if __name__=="__main__":
    checks()
    kind=sys.argv[1]
    n,h,per,law={"light":(16,12,512,"matched"),"deep":(32,16,1024,"matched"),
                 "spectral":(18,12,1024,"spectral")}[kind]
    t=time.monotonic()
    value=model.evolve(n,h,.91,-1.23,"full",30.,30.,5.,2,per,.32,1,0.,law)
    evidence("pilot",dict(name=kind,seconds=time.monotonic()-t,result=value))
    verdict("diagnostic")
