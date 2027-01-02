"""Can one network both restore silenced content from its other half, as mouse premotor cortex does, and let chance decide content?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine

HERE = Path(__file__).parent
NAME = "agency-index-recovery-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("recovery.py","engine.py")}
RING,UNITS,STORED,LINK,BURN,TRIALS,SILENT,PUSH = 8,256,8,.3,1024,48,64,-4.
EVENT,ERASE,AFTER = 64,512,2048
LAGS = (16,64,256,1024)
CROSS = (0.,.03,.3,1.)
FATIGUES = (0.,.25,.5,1.)
# Published reset (Li 2016, silencing.json): after one side of mouse premotor cortex is silenced for 0.5 to 1.3 s, more than
# 80% of the trial-specific selectivity returns; after both sides, or one side with the callosum cut, it does not. The held
# content there resists a large disturbance. The index counts the opposite: content that a small chance event decides.
# Two rings of eight modules stand for the two sides, joined by one link each way of strength c. Fatigue sets how long a
# module keeps a pattern: at 1 it gives way within about 8 steps and chance picks the next, at 0 it stays.
# Silencing: every unit of the first ring, or of both, is pushed off for 64 steps. Agreement: the share of first-ring modules
# near a pattern that hold the same pattern as the copy that was never silenced. Chance: the same for a copy under
# unrelated noise. Kept: modules holding a different pattern 2,048 steps after a chance event's entry module was reset.
# Written before the run, agreement at 256 steps after the silencing ends. (0) With c = 0 the second ring is the same to the
# last unit with and without silencing of the first: a check of the code. (1) At fatigue 1 the agreement after silencing one
# side is within 0.1 of chance at every c. (2) At fatigue 0 and c of 0.3 or 1 the agreement after silencing one side is at
# least 0.5, and after silencing both it is lower by 0.2 or more. (3) No cell has both an agreement of 0.5 or more above
# chance after silencing one side and one or more modules kept.
FORECAST = dict(lag=256,near_chance=.1,restored=.5,both_lower_by=.2,above_chance=.5,kept=1.)


def run(part):
    cross,fatigue,seed = part.split(":")
    c = float(cross)
    engine.FATIGUE = float(fatigue)
    ring = [(a,(a-1)%RING,LINK) for a in range(RING)]+[(RING+a,RING+(a-1)%RING,LINK) for a in range(RING)]
    rng = np.random.default_rng([20272400+int(seed),CROSS.index(c),FATIGUES.index(float(fatigue))])
    noise = np.random.default_rng([20272500+int(seed),CROSS.index(c),FATIGUES.index(float(fatigue))])
    net = engine.Net(2*RING,ring+([(0,2*RING-1,c),(RING,RING-1,c)] if c else []),rng,UNITS,STORED)
    net.tune(noise,24)
    x0,a0 = net.start(noise,TRIALS)
    for t in range(BURN):
        x0,a0 = net.step(x0,a0,net.draw(noise,TRIALS))
    # Silencing
    one,two = np.zeros(net.size(TRIALS),np.float32),np.full(net.size(TRIALS),PUSH,np.float32)
    one[:,:RING] = PUSH
    state = {k:[x0.copy(),a0.copy()] for k in ("never","one","both","unrelated")}
    out = {k:dict(agreement=[],units=[]) for k in ("one","both","unrelated")}
    second_same = True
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
        second_same &= bool((state["never"][0][:,RING:]==state["one"][0][:,RING:]).all())
        if t-SILENT+1 in LAGS:
            for k in out:
                out[k]["agreement"].append(agree(state["never"][0],state[k][0]))
                out[k]["units"].append(float((state["never"][0][:,:RING]==state[k][0][:,:RING]).mean()))
    near = float(net.held(state["never"][0])[1].mean())
    switches = 0.
    xs,as_ = x0.copy(),a0.copy()
    last = net.held(xs)[0]
    for t in range(256):
        xs,as_ = net.step(xs,as_,net.draw(noise,TRIALS))
        i,n = net.held(xs)
        switches += float((n&(i!=last)).mean())/256
        last = np.where(n,i,last)
    # Content a chance event decides, on the same network
    xa,aa,xb,ab = x0.copy(),a0.copy(),x0.copy(),a0.copy()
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
    return dict(silencing=out,second_ring_same=second_same if c==0 else None,time_near_a_pattern=near,switches_per_step=switches,
                held_before=before,kept=float(net.differ(xa,xb).sum(axis=1).mean()),mean_gain=float(net.gain.mean()))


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
        s = lambda w,q="agreement":np.mean([x["silencing"][w][q] for x in v],axis=0).tolist()
        table[k] = dict(networks=len(v),steps_after_silencing=list(LAGS),agreement_one_side=s("one"),agreement_both_sides=s("both"),
                        agreement_chance=s("unrelated"),units_one_side=s("one","units"),units_both_sides=s("both","units"),
                        units_chance=s("unrelated","units"),time_near_a_pattern=m("time_near_a_pattern"),switches_per_step=m("switches_per_step"),
                        held_before_reset=m("held_before"),kept=m("kept"),mean_gain=m("mean_gain"),
                        second_ring_same=all(x["second_ring_same"] is not False for x in v))
    cell = lambda c,g:table[f"{c}:{g}"]
    one = lambda c,g:cell(c,g)["agreement_one_side"][at]
    both = lambda c,g:cell(c,g)["agreement_both_sides"][at]
    chance = lambda c,g:cell(c,g)["agreement_chance"][at]
    grid = [(str(c),str(g)) for c in CROSS for g in FATIGUES]
    checks = dict(second_ring_same_uncoupled=all(cell("0.0",str(g))["second_ring_same"] for g in FATIGUES),
                  summary={f"{c}:{g}":dict(one_side=one(c,g),both_sides=both(c,g),chance=chance(c,g),kept=cell(c,g)["kept"]) for c,g in grid},
                  cells_with_both=[f"{c}:{g}" for c,g in grid if one(c,g)-chance(c,g)>=f["above_chance"] and cell(c,g)["kept"]>=f["kept"]])
    checks["forecast_met"] = dict(
        zero=checks["second_ring_same_uncoupled"],
        chance_decides=all(abs(one(str(c),"1.0")-chance(str(c),"1.0"))<=f["near_chance"] for c in CROSS),
        restored=all(one(c,"0.0")>=f["restored"] and both(c,"0.0")<=one(c,"0.0")-f["both_lower_by"] for c in ("0.3","1.0")),
        never_both=not checks["cells_with_both"])
    return dict(sources=SOURCES,inputs=ids,key="strength of the link between the two rings : fatigue",table=table,checks=checks,forecast=FORECAST,
                scope="Two rings of eight self-tuned modules of 256 units and eight patterns, noise 1, ring links 0.3, gains tuned at each "
                      "fatigue. Silencing pushes every unit of one ring or of both off for 64 steps. Agreement is read on the first "
                      "ring against a copy with the same noise that was never silenced. Four networks of 48 trials per cell.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
