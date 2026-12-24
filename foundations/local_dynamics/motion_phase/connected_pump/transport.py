"""An independent unitary discretisation with a continuity check on every bond."""
import sys
import unittest
from . import pump, trials
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict

GRIDS={"initial":(16,6,512),"medium":(20,8,2048),"fine":(24,12,4096),
       "late":(24,12,8192),"dense":(32,12,4096),"wide":(24,24,4096)}
GRID=tuple((tag,T,g) for g in GRIDS if g!="initial"
           for tag,T in (*pump.PERIODS.items(),*(("fast",t) for t in pump.SPEEDS)))


def execute(tag,T,g):
    steps=6 if tag in pump.READINGS else (1 if tag=="fast" else 5)
    y=pump.propagate(tag,*GRIDS[g],T,steps,method="cayley")
    val=trials.fitted(y["position"])
    return dict(setting=[tag,T,g],**y,fit=val,measured=pump.score(tag,val))


def tests():
    from . import test_trials, test_walk
    suite=unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(x)
                             for x in (test_trials,test_walk))
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise AssertionError("current checks")


def review(packets):
    grid={}
    for p,files in packets:
        index=int(p["index"])
        z=files["cycle.json"]
        if index in grid or tuple(z["setting"])!=GRID[index]:
            raise ValueError("unmatched path")
        grid[index]=z
    if set(grid)!=set(range(len(GRID))):
        raise ValueError("missing paths")
    return [grid[i] for i in sorted(grid)]


if __name__=="__main__":
    tag=sys.argv[1]
    if tag=="pilot":
        tests()
        evidence("first",{n:execute(n,t,"initial") for n,t in pump.PERIODS.items()})
    elif tag=="score":
        tests()
        trials_in,hashes=parents("connect-current")
        evidence("cycles",dict(rows=review(trials_in),inputs=hashes))
    else:
        evidence("cycle",execute(*GRID[int(tag)]))
    verdict("diagnostic")
