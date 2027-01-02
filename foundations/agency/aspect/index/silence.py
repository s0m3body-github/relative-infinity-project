"""Can a reading of how complex a pulse response is differ from the content kept after the entry point is reset?"""
import json
from math import log2
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index.engine import Net,phrases

HERE = Path(__file__).parent
NAME = "agency-index-silence-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("silence.py","engine.py")}
COUNT,UNITS,STORED,LINK,BURN,EVENT,ERASE,AFTER,TRIALS = 16,256,8,.3,1024,64,512,3584,48
PULSED,WINDOW,PULSE,PUSH = 192,256,8,3.
CASES = ("ring","chain","pairs","all","lasso","random","layers","fan")
STATES = {"awake":1.,"sedated":.5}
# Sixteen modules. Every driven module receives links of total strength 0.3. ring, chain, pairs, all and lasso as in back.py.
# random: two sources drawn at random for every module. layers: four layers of four, each module driven by all four of the
# layer before. fan: module 0 drives every other module. The event and the pulse enter at module 0.
# Kept: for 64 steps module 0 receives unrelated noise, 512 steps after the start it is reset to the undisturbed copy, and the
# reading is the number of modules holding a different pattern 3,584 steps later.
# Pulse complexity: in 192 trials with independent noise, module 0 is pushed towards its first pattern for 8 steps. The mean
# overlap of every module with every one of its patterns is followed for 256 steps and marked where it leaves the largest
# excursion of the 256 steps before the pulse. The reading is the Lempel-Ziv phrase count of that table times log2(L)/L.
# Written before the run, awake unless stated. (1) chain, layers and fan reach at least half of the ring's pulse complexity
# and keep at most a tenth of what the ring keeps. (2) pairs keep at least 0.3 modules while at most two modules respond to
# the pulse. (3) Sedated (all couplings halved), the ring falls below half of its awake value on both readings. (4) Across
# the eight wirings the two readings have a rank correlation below 0.5.
FORECAST = dict(forward_complexity=.5,forward_kept=.1,pairs_kept=.3,pairs_responding=2,sedated=.5,rank_correlation=.5)


def wiring(case,rng):
    n = COUNT
    if case=="ring":
        src = [[(a-1)%n] for a in range(n)]
    elif case=="chain":
        src = [[]]+[[a-1] for a in range(1,n)]
    elif case=="pairs":
        src = [[a^1] for a in range(n)]
    elif case=="all":
        src = [[b for b in range(n) if b!=a] for a in range(n)]
    elif case=="lasso":
        src = [[]]+[[a-1] for a in range(1,8)]+[[7,n-1]]+[[a-1] for a in range(9,n)]
    elif case=="random":
        src = [list(rng.choice([b for b in range(n) if b!=a],2,replace=False)) for a in range(n)]
    elif case=="layers":
        src = [[] if a<4 else list(range(4*(a//4)-4,4*(a//4))) for a in range(n)]
    else:
        src = [[]]+[[0] for a in range(1,n)]
    return [(a,int(b),LINK/len(row)) for a,row in enumerate(src) for b in row]


def run(part):
    case,state,seed = part.split(":")
    factor = STATES[state]
    rng = np.random.default_rng([20271700+int(seed),CASES.index(case)])
    noise = np.random.default_rng([20271800+int(seed),CASES.index(case),list(STATES).index(state)])
    net = Net(COUNT,wiring(case,rng),rng,UNITS,STORED)
    net.tune(noise,24)
    # Content kept after the reset
    xa,aa = net.start(noise,TRIALS)
    for t in range(BURN):
        xa,aa = net.step(xa,aa,net.draw(noise,TRIALS),factor)
    xb,ab,xc,ac = xa.copy(),aa.copy(),xa.copy(),aa.copy()
    for t in range(ERASE+AFTER):
        if t==ERASE:
            before = net.differ(xa,xb)
            xb[:,0],ab[:,0] = xa[:,0],aa[:,0]
        za = net.draw(noise,TRIALS)
        zb = za
        if t<EVENT:
            zb = za.copy()
            zb[:,0] = noise.standard_normal((TRIALS,UNITS),dtype=np.float32)
        xa,aa = net.step(xa,aa,za,factor)
        xb,ab = net.step(xb,ab,zb,factor)
        xc,ac = net.step(xc,ac,net.draw(noise,TRIALS),factor)
    after,free = net.differ(xa,xb),net.differ(xa,xc)
    out = dict(held_before=float(before.sum(axis=1).mean()),held=float(after.sum(axis=1).mean()),ceiling=float(free.sum(axis=1).mean()),
               entry_units=float((xa[:,0]!=xb[:,0]).mean()),time_near_a_pattern=float(net.held(xa)[1].mean()))
    # Response to a pulse
    x,a = net.start(noise,PULSED)
    for t in range(BURN):
        x,a = net.step(x,a,net.draw(noise,PULSED),factor)
    push = np.zeros(net.size(PULSED),np.float32)
    push[:,0] = PUSH*net.xi[0,0]
    trace = np.zeros((2*WINDOW,COUNT,STORED))
    for t in range(2*WINDOW):
        x,a = net.step(x,a,net.draw(noise,PULSED),factor,push if WINDOW<=t<WINDOW+PULSE else 0.)
        trace[t] = net.overlaps(x).mean(axis=0)
    base = trace[:WINDOW]
    centre = base.mean(axis=0)
    limit = float(np.abs(base-centre).max())
    marks = np.abs(trace[WINDOW:]-centre)>limit            # (time, modules, patterns)
    def complexity(m):
        flat = np.ascontiguousarray(m.reshape(WINDOW,-1).T).astype(np.uint8)
        flat = flat[np.argsort(-flat.sum(axis=1),kind="stable")]
        p = float(flat.mean())
        c = phrases(flat.tobytes())*log2(flat.size)/flat.size if p>0 else 0.
        entropy = -p*log2(p)-(1-p)*log2(1-p) if 0<p<1 else 0.
        return c,(c/entropy if entropy else 0.),p
    c,cn,p = complexity(marks)
    c1,cn1,p1 = complexity(marks[:,1:])
    out.update(pulse_complexity=c,pulse_complexity_over_entropy=cn,marked_share=p,pulse_complexity_without_entry=c1,
               pulse_complexity_without_entry_over_entropy=cn1,modules_responding=int(marks.any(axis=(0,2)).sum()),
               last_marked_step=int(np.flatnonzero(marks.any(axis=(1,2))).max()) if marks.any() else 0,baseline_limit=limit)
    return out


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        case,state,seed = p.split(":")
        cells.setdefault(f"{case}:{state}",[]).append(r["row"])
    table = {k:dict({q:float(np.mean([x[q] for x in v])) for q in v[0]},networks=len(v),
                    held_by_network=[x["held"] for x in v],pulse_complexity_by_network=[x["pulse_complexity"] for x in v])
             for k,v in cells.items()}
    awake = {c:table[f"{c}:awake"] for c in CASES}
    rank = lambda v:np.argsort(np.argsort(v)).astype(float)
    corr = lambda q:float(np.corrcoef(rank([awake[c]["held"] for c in CASES]),rank([awake[c][q] for c in CASES]))[0,1])
    ring = awake["ring"]
    checks = dict(forward={c:dict(complexity_over_ring=awake[c]["pulse_complexity"]/max(ring["pulse_complexity"],1e-9),
                                  kept_over_ring=awake[c]["held"]/max(ring["held"],1e-9)) for c in ("chain","layers","fan")},
                  pairs=dict(kept=awake["pairs"]["held"],modules_responding=awake["pairs"]["modules_responding"]),
                  sedated_ring=dict(complexity=table["ring:sedated"]["pulse_complexity"]/max(ring["pulse_complexity"],1e-9),
                                    kept=table["ring:sedated"]["held"]/max(ring["held"],1e-9)),
                  rank_correlation=dict(pulse_complexity=corr("pulse_complexity"),over_entropy=corr("pulse_complexity_over_entropy"),
                                        without_entry=corr("pulse_complexity_without_entry"),modules_responding=corr("modules_responding")))
    f = FORECAST
    checks["forecast_met"] = dict(
        forward=all(v["complexity_over_ring"]>=f["forward_complexity"] and v["kept_over_ring"]<=f["forward_kept"] for v in checks["forward"].values()),
        pairs=checks["pairs"]["kept"]>=f["pairs_kept"] and checks["pairs"]["modules_responding"]<=f["pairs_responding"],
        sedated=max(checks["sedated_ring"].values())<f["sedated"],
        uncorrelated=checks["rank_correlation"]["pulse_complexity"]<f["rank_correlation"])
    return dict(sources=SOURCES,inputs=ids,key="wiring : state",table=table,checks=checks,forecast=FORECAST,
                scope="Sixteen self-tuned modules of 256 units and eight patterns, noise 1, every driven module receiving links of "
                      "total strength 0.3. Held: modules holding a different pattern 3,584 steps after module 0, where a chance event "
                      "entered, was reset. Pulse complexity: Lempel-Ziv phrase count, times log2(L)/L, of the table of significant "
                      "trial-averaged pattern overlaps in the 256 steps after module 0 was pushed towards one pattern, over 192 trials. "
                      "It is an analogue of the perturbational complexity index inside this model and not that index.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
