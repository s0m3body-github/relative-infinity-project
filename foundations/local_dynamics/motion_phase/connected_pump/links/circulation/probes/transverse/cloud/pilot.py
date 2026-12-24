"""Check both propagators and size a production block on a worker."""
import sys
import time
import unittest
import numpy as np
from rip_queue.science import evidence, verdict
from . import dynamics as c, test_cloud


def checks():
    if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(test_cloud)).wasSuccessful():
        raise AssertionError("cloud tests")


if __name__=="__main__":
    checks()
    law,size=sys.argv[1:]
    n,h,r,p={"base":(16,10,24,4),"fine":(20,14,24,6)}[size]
    g=c.grid(n,h,r,p,.5*np.pi,.15,30.,30.)
    start=time.monotonic()
    E,U,meta=c.prepare(g,48,72)
    launch=time.monotonic()
    v=c.evolve(g,E[:4],U[:,:,:4],.5,[.25,.5,.75,1.],law,.30 if law=="local" else 768)
    evidence("pilot",dict(solver=law,shape=size,init=launch-start,elapsed=time.monotonic()-launch,
                          E=E.tolist(),info=meta,side=v["side"].tolist(),norm=v["error"],steps=v["steps"],
                          recoil_per_ms=c.model.pump.RATE,printed_interval_ms=50/c.model.pump.RATE))
    verdict("diagnostic")
