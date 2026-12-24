"""Run the pair and transport checks on the scheduler."""
import unittest
from rip_queue.science import evidence, verdict
from rip_queue.data import sha
from . import pair as p

if __name__=="__main__":
    names = [__package__+".test_"+s for s in ("pair","transport")]
    suite = unittest.defaultTestLoader.loadTestsFromNames(names)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    sources = {f:sha(p.HERE/f) for f in ("pair.py","transport.py","test_pair.py","test_transport.py")}
    evidence("summary",dict(ok=result.wasSuccessful(),tests=result.testsRun,sources=sources))
    verdict("diagnostic" if result.wasSuccessful() else "gap")
