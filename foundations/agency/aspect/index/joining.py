"""Two loops joined by a weak link: is acting as one set by the strength of the link or by whether the event crossed in time?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index.engine import Net

HERE = Path(__file__).parent
NAME = "agency-index-joining-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("joining.py","engine.py")}
RING,UNITS,STORED,LINK,BURN,EVENT,AFTER,TRIALS = 8,256,8,.3,1024,64,3584,48
CROSS = (.001,.003,.01,.03)
ERASE = (64,128,512,2048)
# After subjects.py: two rings of eight returned 0.86 of a reset ring's content at cross strength 0.03, a tenth of a ring link,
# against a forecast of at most 0.2. Here the cross link is weaker and the whole first ring is reset 64 to 2,048 steps after
# the event began. Written before the run. (0) In a trial where the second ring differs in no unit at the reset, nothing is
# left afterwards: a check of the code. (1) In trials where the second ring does differ in some unit at the reset, the first
# ring later holds at least 0.7 of what it holds without a reset, at every strength and reset time with at least twenty such
# trials. (2) The share of trials in which the event has crossed grows with the reset time at every strength and with the
# strength at every reset time (slack 0.05), and is below 0.2 at strength 0.001 and reset time 64.
FORECAST = dict(returned_when_crossed=.7,least_trials=20,slack=.05,weakest_earliest=.2)


def run(part):
    cross,erase,seed = part.split(":")
    c,erase = float(cross),int(erase)
    ring = [(a,(a-1)%RING,LINK) for a in range(RING)]+[(RING+a,RING+(a-1)%RING,LINK) for a in range(RING)]
    rng = np.random.default_rng([20272100+int(seed),CROSS.index(c)])
    noise = np.random.default_rng([20272200+int(seed),CROSS.index(c),erase])
    net = Net(2*RING,ring+[(0,2*RING-1,c),(RING,RING-1,c)],rng,UNITS,STORED)
    net.tune(noise,24)
    xa,aa = net.start(noise,TRIALS)
    for t in range(BURN):
        xa,aa = net.step(xa,aa,net.draw(noise,TRIALS))
    xb,ab = xa.copy(),aa.copy()
    for t in range(erase+AFTER):
        if t==erase:
            crossed = (xa[:,RING:]!=xb[:,RING:]).any(axis=(1,2))|(aa[:,RING:]!=ab[:,RING:]).any(axis=(1,2))
            xn,an = xb.copy(),ab.copy()
            xb[:,:RING],ab[:,:RING] = xa[:,:RING],aa[:,:RING]
        za = net.draw(noise,TRIALS)
        zb = za
        if t<EVENT:
            zb = za.copy()
            zb[:,0] = noise.standard_normal((TRIALS,UNITS),dtype=np.float32)
        xa,aa = net.step(xa,aa,za)
        xb,ab = net.step(xb,ab,zb)
        if t>=erase:
            xn,an = net.step(xn,an,zb)
    reset,kept = net.differ(xa,xb)[:,:RING].sum(axis=1),net.differ(xa,xn)[:,:RING].sum(axis=1)
    return dict(crossed=crossed.tolist(),held_after_reset=reset.tolist(),held_without_reset=kept.tolist(),
                units_after_reset=(xa!=xb).mean(axis=(1,2)).tolist())


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        c = cells.setdefault(p.rsplit(":",1)[0],dict(crossed=[],reset=[],kept=[],units=[]))
        for k,q in (("crossed","crossed"),("reset","held_after_reset"),("kept","held_without_reset"),("units","units_after_reset")):
            c[k] += r["row"][q]
    table = {}
    for k,c in cells.items():
        x,r,w,u = (np.array(c[q],float) for q in ("crossed","reset","kept","units"))
        on = x>0
        table[k] = dict(trials=len(x),crossed_share=float(on.mean()),crossed_trials=int(on.sum()),
                        held_without_reset=float(w.mean()),held_after_reset=float(r.mean()),
                        returned_share=float(r.mean()/max(w.mean(),1e-9)),
                        returned_share_when_crossed=float(r[on].mean()/max(w[on].mean(),1e-9)) if on.any() else None,
                        largest_left_when_not_crossed=float(u[~on].max()) if (~on).any() else 0.)
    f = FORECAST
    share = lambda c,e:table[f"{c}:{e}"]["crossed_share"]
    checks = dict(largest_left_when_not_crossed=max(v["largest_left_when_not_crossed"] for v in table.values()),
                  returned_when_crossed={k:v["returned_share_when_crossed"] for k,v in table.items() if v["crossed_trials"]>=f["least_trials"]},
                  crossed_share={str(c):[share(c,e) for e in ERASE] for c in CROSS})
    checks["forecast_met"] = dict(
        zero=checks["largest_left_when_not_crossed"]==0,
        returned=all(v>=f["returned_when_crossed"] for v in checks["returned_when_crossed"].values()),
        crossing=all(share(c,b)>=share(c,a)-f["slack"] for c in CROSS for a,b in zip(ERASE,ERASE[1:]))
                 and all(share(b,e)>=share(a,e)-f["slack"] for e in ERASE for a,b in zip(CROSS,CROSS[1:]))
                 and share(.001,64)<f["weakest_earliest"])
    return dict(sources=SOURCES,inputs=ids,key="strength of the cross link : steps from the start of the event to the reset of the first ring",
                table=table,checks=checks,forecast=FORECAST,
                scope="Two rings of eight self-tuned modules of 256 units, ring links 0.3, joined by one weak link each way. The event is "
                      "64 steps of unrelated noise in module 0. Crossed: the second ring differs in at least one unit or fatigue value "
                      "when the first ring is reset. Held: modules of the first ring holding a different pattern 3,584 steps after "
                      "the reset. Four networks of 48 trials per cell.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
