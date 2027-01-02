"""Two sides that hold the same content: does redundancy restore a silenced side, and what does it cost in content chance can decide?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine

HERE = Path(__file__).parent
NAME = "agency-index-redundant-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("redundant.py","engine.py")}
RING,UNITS,STORED,LINK,BURN,TRIALS,SILENT,PUSH = 8,256,8,.3,1024,48,64,-4.
EVENT,ERASE,AFTER = 64,512,2048
LAGS = (16,64,256,1024)
CROSS = (0.,.1,.3,1.,3.)
FATIGUES = (0.,1.)
# recovery.py: two rings joined by one link, each module holding its own content, never restored a silenced ring. The
# agreement with the copy that was never silenced was 0.10 to 0.32, the level of a random pattern, after silencing one ring
# and after silencing both, at every coupling and fatigue. Mouse premotor cortex restores more than 80% (Li 2016). There
# both sides hold the same content. Here every module is linked both ways with its counterpart in the other ring, pattern k
# with pattern k, at strength c. The ring links inside each side are as before.
# Written before the run, agreement at 256 steps after the silencing ends. (1) Without the links the agreement after
# silencing one side stays below 0.25. (2) At c of 1 and 3 it is at least 0.5 after silencing one side and at most 0.25 after
# silencing both, at both fatigues. (3) Where one side is restored, counterparts hold the same pattern in at least 0.8 of
# the cases. (4) At fatigue 1 and c of 1 a chance event still leaves at least one module of the first ring decided after the
# reset, so one network does both. (5) The first-ring modules a chance event decides at c of 1 and 3 are no more than 1.25
# times those at c = 0: the second copy adds robustness and no content.
FORECAST = dict(lag=256,unlinked=.25,restored=.5,both_sides=.25,counterparts=.8,kept=1.,content_ratio=1.25)


def run(part):
    cross,fatigue,seed = part.split(":")
    c = float(cross)
    engine.FATIGUE = float(fatigue)
    edges = [(a,(a-1)%RING,LINK) for a in range(RING)]+[(RING+a,RING+(a-1)%RING,LINK) for a in range(RING)]
    if c:
        edges += [(a,RING+a,c) for a in range(RING)]+[(RING+a,a,c) for a in range(RING)]
    rng = np.random.default_rng([20272600+int(seed),CROSS.index(c),FATIGUES.index(float(fatigue))])
    noise = np.random.default_rng([20272700+int(seed),CROSS.index(c),FATIGUES.index(float(fatigue))])
    net = engine.Net(2*RING,edges,rng,UNITS,STORED)
    net.order[np.abs(net.target-net.source)==RING] = np.arange(STORED)      # counterparts: pattern k with pattern k
    net.tune(noise,24)
    x0,a0 = net.start(noise,TRIALS)
    for t in range(BURN):
        x0,a0 = net.step(x0,a0,net.draw(noise,TRIALS))
    one,two = np.zeros(net.size(TRIALS),np.float32),np.full(net.size(TRIALS),PUSH,np.float32)
    one[:,:RING] = PUSH
    state = {k:[x0.copy(),a0.copy()] for k in ("never","one","both","unrelated")}
    out = {k:dict(agreement=[]) for k in ("one","both","unrelated")}
    def agree(xa,xb):
        (ia,na),(ib,nb) = net.held(xa),net.held(xb)
        return float((na&nb&(ia==ib))[:,:RING].sum()/max(na[:,:RING].sum(),1))
    for t in range(SILENT+LAGS[-1]+1):
        z = net.draw(noise,TRIALS)
        on = t<SILENT
        state["never"] = list(net.step(*state["never"],z))
        state["one"] = list(net.step(*state["one"],z,ext=one if on else 0.))
        state["both"] = list(net.step(*state["both"],z,ext=two if on else 0.))
        state["unrelated"] = list(net.step(*state["unrelated"],net.draw(noise,TRIALS)))
        if t-SILENT+1 in LAGS:
            for k in out:
                out[k]["agreement"].append(agree(state["never"][0],state[k][0]))
    i,n = net.held(state["never"][0])
    both_near = n[:,:RING]&n[:,RING:]
    counterparts = float((both_near&(i[:,:RING]==i[:,RING:])).sum()/max(both_near.sum(),1))
    xa,aa,xb,ab = x0.copy(),a0.copy(),x0.copy(),a0.copy()
    for t in range(ERASE+AFTER):
        if t==ERASE:
            xb[:,0],ab[:,0] = xa[:,0],aa[:,0]
        za = net.draw(noise,TRIALS)
        zb = za
        if t<EVENT:
            zb = za.copy()
            zb[:,0] = noise.standard_normal((TRIALS,UNITS),dtype=np.float32)
        xa,aa = net.step(xa,aa,za)
        xb,ab = net.step(xb,ab,zb)
    d = net.differ(xa,xb)
    return dict(silencing=out,counterparts_same=counterparts,time_near_a_pattern=float(n.mean()),
                kept_first_ring=float(d[:,:RING].sum(axis=1).mean()),kept_second_ring=float(d[:,RING:].sum(axis=1).mean()),
                kept_in_either_of_a_pair=float((d[:,:RING]|d[:,RING:]).sum(axis=1).mean()),mean_gain=float(net.gain.mean()))


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    f = FORECAST
    at = LAGS.index(f["lag"])
    table = {}
    for k,v in cells.items():
        m = lambda q:float(np.mean([x[q] for x in v]))
        s = lambda w:np.mean([x["silencing"][w]["agreement"] for x in v],axis=0).tolist()
        table[k] = dict(networks=len(v),steps_after_silencing=list(LAGS),agreement_one_side=s("one"),agreement_both_sides=s("both"),
                        agreement_unrelated_noise=s("unrelated"),**{q:m(q) for q in ("counterparts_same","time_near_a_pattern",
                        "kept_first_ring","kept_second_ring","kept_in_either_of_a_pair","mean_gain")})
    one = lambda c,g:table[f"{c}:{g}"]["agreement_one_side"][at]
    both = lambda c,g:table[f"{c}:{g}"]["agreement_both_sides"][at]
    kept = lambda c,g:table[f"{c}:{g}"]["kept_first_ring"]
    strong,fat = ("1.0","3.0"),[str(g) for g in FATIGUES]
    checks = dict(summary={k:dict(one_side=v["agreement_one_side"][at],both_sides=v["agreement_both_sides"][at],
                                  counterparts_same=v["counterparts_same"],kept_first_ring=v["kept_first_ring"]) for k,v in table.items()},
                  content_ratio={f"{c}:{g}":kept(c,g)/max(kept("0.0",g),1e-9) for c in strong for g in fat})
    restored = [(c,g) for c in [str(x) for x in CROSS] for g in fat if one(c,g)>=f["restored"]]
    checks["restored_cells"] = [f"{c}:{g}" for c,g in restored]
    checks["forecast_met"] = dict(
        unlinked=all(one("0.0",g)<f["unlinked"] for g in fat),
        restored=all(one(c,g)>=f["restored"] and both(c,g)<=f["both_sides"] for c in strong for g in fat),
        counterparts=bool(restored) and all(table[f"{c}:{g}"]["counterparts_same"]>=f["counterparts"] for c,g in restored),
        does_both=one("1.0","1.0")>=f["restored"] and kept("1.0","1.0")>=f["kept"],
        no_added_content=all(v<=f["content_ratio"] for v in checks["content_ratio"].values()))
    return dict(sources=SOURCES,inputs=ids,key="strength of the links between counterparts : fatigue",table=table,checks=checks,forecast=FORECAST,
                scope="Two rings of eight self-tuned modules of 256 units and eight patterns, noise 1, ring links 0.3, every module linked "
                      "both ways with its counterpart in the other ring, like pattern with like. Silencing pushes every unit of one ring "
                      "or of both off for 64 steps. Agreement is read on the first ring against a copy with the same noise that was "
                      "never silenced. Kept: modules holding a different pattern 2,048 steps after the entry module of a chance event "
                      "was reset. Four networks of 48 trials per cell.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
