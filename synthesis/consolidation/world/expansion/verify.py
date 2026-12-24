"""Check the material memory and recover two constant-drive solutions."""
import unittest
from rip_queue.science import verdict,evidence
from . import memory as m

if __name__=="__main__":
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_memory")
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    rows = {}
    for tau in (1/365.25,1.,2.e4,1e9):
        h = m.b.r.H["local0"]
        x,z = [m.simulate(h,.3,4e9,tau,False,n) for n in (24,48)]
        agreement = m.refine(x,z,h)
        rows[str(tau)] = dict(check=agreement,rate=z["rate"],optical=z["optical"],
                              energy=z["spent"],TW=m.evaluate(z)["TW"])
    ok = result.wasSuccessful() and all(v["check"][0]<1e-9 and v["check"][1]<1e-23 for v in rows.values())
    evidence("summary",dict(ok=ok,tests=result.testsRun,rows=rows))
    verdict("diagnostic" if ok else "gap")
