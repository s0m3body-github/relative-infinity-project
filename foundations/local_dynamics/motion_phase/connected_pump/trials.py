"""Cross the measured paths with numerical, timing and contact controls."""
import sys
import unittest
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import pump

GRIDS={"medium":(20,8,2048),"fine":(24,12,4096),"time":(24,12,8192),
       "space":(32,12,4096),"momentum":(24,24,4096),"small":(16,6,1024)}
# Controls on a single bond per cell, or on all rates with the laboratory drive held fixed.
TRIALS={"intact":(1.,1.),"cut":(0.,1.),"weak":(.1,1.),"half":(.5,1.),
        "slow":(1.,.5),"quick":(1.,2.),"mass":(1.,171/170.93633)}
GRID=tuple((tag,T,g,variant) for variant in TRIALS for g in GRIDS
     if variant=="intact" or g in ("medium","fine")
     for tag,T in pump.PERIODS.items())+tuple(("fast",T,g,"intact")
     for g in GRIDS for T in pump.SPEEDS)


def fitted(positions):
    # Displacement starts at zero. Also keep every individual cycle and the last ratio.
    x=np.arange(1,len(positions)+1,dtype=float)
    return float((x@positions)/(x@x))


def packet(i):
    tag,T,grid,variant=GRID[i]
    n,nk,steps=GRIDS[grid]
    link,pace=TRIALS[variant]
    cycles=6 if tag in pump.READINGS else (1 if tag=="fast" else 5)
    trial=pump.propagate(tag,n,nk,steps,T,cycles,link,pace)
    drift=fitted(trial["position"])
    slow=pump.winding(tag,n,nk,128,link)
    return dict(index=i,setting=GRID[i],grid=[n,nk,steps],link=link,pace=pace,
                fit=drift,endpoint=trial["position"][-1]/cycles,limit=slow,
                measurement=pump.score(tag,drift) if variant=="intact" else None,**trial)


def reduce(packets):
    rows={}
    for p,files in packets:
        trial=files["cycle.json"]
        i=int(p["index"])
        if trial["index"]!=i or tuple(trial["setting"])!=GRID[i] or GRID[i] in rows:
            raise ValueError("unmatched cycle")
        rows[GRID[i]]=trial
    if set(rows)!=set(GRID):
        raise ValueError("missing cycle")
    out=[]
    for tag,T,v in sorted({(k[0],k[1],k[3]) for k in rows}):
        rr={g:rows[tag,T,g,v] for g in GRIDS if (tag,T,g,v) in rows}
        base=rr["fine"]
        out.append(dict(path=tag,ms=T,variant=v,fit=base["fit"],limit=base["limit"],
                  measured=base["measurement"],positions=base["position"],
                  crossing=base["crossing"],excitation=base["excitation"],
                  norm_error=max(x["norm_error"] for x in rr.values()),
                  signed_changes={k:x["fit"]-base["fit"] for k,x in rr.items()}))
    return out


if __name__=="__main__":
    tag=sys.argv[1]
    if tag=="score":
        from . import test_trials, test_walk
        tests=unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(x)
                                for x in (test_trials,test_walk))
        if not unittest.TextTestRunner().run(tests).wasSuccessful():
            raise AssertionError("protocol")
        packets,hashes=parents("connect-drift")
        evidence("drift",dict(results=reduce(packets),inputs=hashes))
    else:
        evidence("cycle",packet(int(tag)))
    verdict("diagnostic")
