"""Short runs for the scalar energy exchange, reversal and analytic profile."""
import unittest
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import carrier as c

if __name__=="__main__":
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_carrier")
    tests = unittest.TextTestRunner(verbosity=2).run(suite)
    rows = {}
    for n in c.MESH:
        s = c.initial(n,"base","low",1.,.5)
        z0,q0 = s.z.copy(),c.charge(s)
        a,b,_ = c.energy(s)
        c.advance(s,12*n)
        u,v,w = c.energy(s)
        dq = float(np.max(abs(c.charge(s)-q0)))
        c.advance(s,-12*n)
        rows[n] = dict(charge=dq,reverse=float(np.max(abs(s.z-z0))),
                       matter=u-a,background=v-b,total=(u-a)+(v-b),stress=w)
    ok = tests.wasSuccessful() and max(x["reverse"] for x in rows.values())<1.e-10
    evidence("summary",dict(tests=tests.testsRun,ok=ok,rows=rows,
        sources={s:sha(Path(__file__).parent/s) for s in ("carrier.py","test_carrier.py","verify.py")}))
    verdict("diagnostic" if ok else "gap")
