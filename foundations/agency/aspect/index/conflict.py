"""Is a module that receives two inputs of equal strength the place where chance decides most?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine

HERE = Path(__file__).parent
NAME = "agency-index-conflict-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("conflict.py","engine.py")}
RING,UNITS,STORED,LINK,BURN,TRIALS,EVENT,ERASE,AFTER = 8,256,8,.3,1024,48,64,512,2048
CROSS = (.1,.2,.25,.3,.35,.4,.5,.7)
# Seen twice (subjects.py, recovery.py): two rings of eight joined by one link each way keep far more of a chance event when
# the joining link equals the ring link of 0.3 (5.1 to 11.7 modules at the reset, against 0.5 to 2.2 at 0.03 and at 1).
# Modules 0 and 8 then receive two inputs of equal strength that ask for different patterns. The same networks are used at
# every strength here, so only the strength of the joining link changes.
# Written before the run. (1) The modules holding a different pattern 2,048 steps after the entry module was reset are at
# least 1.5 times as many at 0.3 as at 0.1 and as at 0.7. (2) The largest value lies at 0.25, 0.3 or 0.35. (3) Modules 0 and
# 8 change their held pattern most often at the strength where most is kept.
FORECAST = dict(ratio=1.5,peak=[.25,.3,.35])


def run(part):
    cross,seed = part.split(":")
    c = float(cross)
    ring = [(a,(a-1)%RING,LINK) for a in range(RING)]+[(RING+a,RING+(a-1)%RING,LINK) for a in range(RING)]
    rng = np.random.default_rng([20273200+int(seed)])                       # the same networks at every strength
    noise = np.random.default_rng([20273300+int(seed),CROSS.index(c)])
    net = engine.Net(2*RING,ring+[(0,2*RING-1,c),(RING,RING-1,c)],rng,UNITS,STORED)
    net.tune(noise,24)
    xa,aa = net.start(noise,TRIALS)
    last,changes = None,np.zeros(2*RING)
    for t in range(BURN):
        xa,aa = net.step(xa,aa,net.draw(noise,TRIALS))
        if t>=BURN-512:
            i,n = net.held(xa)
            if last is not None:
                changes += (n&(i!=last)).mean(axis=0)/511
            last = np.where(n,i,last) if last is not None else i
    xb,ab,xc,ac = xa.copy(),aa.copy(),xa.copy(),aa.copy()
    for t in range(ERASE+AFTER):
        if t==ERASE:
            before = float(net.differ(xa,xb).sum(axis=1).mean())
            xb[:,0],ab[:,0] = xa[:,0],aa[:,0]
        za = net.draw(noise,TRIALS)
        zb = za
        if t<EVENT:
            zb = za.copy()
            zb[:,0] = noise.standard_normal((TRIALS,UNITS),dtype=np.float32)
        xa,aa = net.step(xa,aa,za)
        xb,ab = net.step(xb,ab,zb)
        xc,ac = net.step(xc,ac,net.draw(noise,TRIALS))
    return dict(held_before=before,kept=float(net.differ(xa,xb).sum(axis=1).mean()),ceiling=float(net.differ(xa,xc).sum(axis=1).mean()),
                changes_at_the_joined_modules=float(changes[[0,RING]].mean()),changes_elsewhere=float(np.delete(changes,[0,RING]).mean()),
                gain_at_the_joined_modules=float(net.gain[[0,RING]].mean()),gain_elsewhere=float(np.delete(net.gain,[0,RING],axis=0).mean()),
                time_near_a_pattern=float(net.held(xa)[1].mean()))


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.split(":")[0],[]).append(r["row"])
    table = {k:dict({q:float(np.mean([x[q] for x in v])) for q in v[0]},kept_by_network=[x["kept"] for x in v]) for k,v in cells.items()}
    kept = {c:table[str(c)]["kept"] for c in CROSS}
    top = max(CROSS,key=lambda c:kept[c])
    busiest = max(CROSS,key=lambda c:table[str(c)]["changes_at_the_joined_modules"])
    f = FORECAST
    checks = dict(kept=kept,most_kept_at=top,joined_modules_change_most_at=busiest,
                  ratio_to_weak=kept[.3]/max(kept[.1],1e-9),ratio_to_strong=kept[.3]/max(kept[.7],1e-9))
    checks["forecast_met"] = dict(peak_at_equal=min(checks["ratio_to_weak"],checks["ratio_to_strong"])>=f["ratio"],
                                  where=top in f["peak"],changes=busiest==top)
    checks["kept"] = {str(c):v for c,v in kept.items()}
    return dict(sources=SOURCES,inputs=ids,key="strength of the link joining the two rings",table=table,checks=checks,forecast=FORECAST,
                scope="Two rings of eight self-tuned modules of 256 units and eight patterns, noise 1, ring links 0.3, joined by one link "
                      "each way into modules 0 and 8. The same four networks at every strength, 48 trials each.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
