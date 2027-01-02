"""Does a margin above the self-tuned gain let one side restore the other, and what happens then to content chance decides?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine

HERE = Path(__file__).parent
NAME = "agency-index-margin-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("margin.py","engine.py")}
RING,UNITS,STORED,LINK,CROSS,BURN,TRIALS,SILENT,PUSH = 8,256,8,.3,1.,1024,48,64,-4.
EVENT,ERASE,AFTER = 64,512,2048
LAGS = (16,64,256,1024)
MARGINS = (1.,1.5,2.,3.,4.,6.,10.)
FATIGUES = (0.,1.)
# redundant.py: with counterparts linked like with like at strength 1 they hold the same pattern in 0.98 to 1.00 of cases,
# and 256 steps after one side is silenced it still agrees with the never-silenced copy in only 0.11 to 0.14 of cases.
# Reading to test: every unit tunes its gain until it flips at a fixed rate, with both sides present. That leaves no margin,
# so the second side loses the shared pattern as soon as the first falls silent. Here every tuned gain is multiplied by a
# margin after the tuning, and the second side is read at the last silent step.
# Written before the run. (1) At margin 1 and fatigue 0 the second side agrees with the never-silenced copy in less than
# half of the cases at the last silent step. (2) At margins 2 and 3 and fatigue 0 it agrees in at least 0.8, the first side
# is restored to at least 0.5 at 256 steps, and silencing both sides leaves at most 0.25. (3) At fatigue 0 and margins 2 and
# 3 a chance event leaves less than half a module of the first ring decided. (4) No cell both restores the first side to 0.5
# and leaves one module or more decided by a chance event.
# First run, margins 1 to 3 (margin_first_results.json): (1), (3) and (4) met, (2) failed. At the last silent step the second
# side agreed in 0.00, 0.07, 0.13 and 0.20 of cases at margins 1, 1.5, 2 and 3 without fatigue. The counterpart supplies half
# of the field that holds a pattern, so a margin of 3 leaves the lone side near its limit. Written before the second run:
# (5) at margins 6 and 10 without fatigue the second side agrees in at least 0.8 at the last silent step and the first side
# is restored to at least 0.5 at 256 steps, while silencing both leaves at most 0.25.
FORECAST = dict(lag=256,lost=.5,held=.8,restored=.5,both_sides=.25,decided_below=.5,kept=1.)


def run(part):
    margin,fatigue,seed = part.split(":")
    engine.FATIGUE = float(fatigue)
    edges = [(a,(a-1)%RING,LINK) for a in range(RING)]+[(RING+a,RING+(a-1)%RING,LINK) for a in range(RING)]
    edges += [(a,RING+a,CROSS) for a in range(RING)]+[(RING+a,a,CROSS) for a in range(RING)]
    rng = np.random.default_rng([20272800+int(seed),FATIGUES.index(float(fatigue))])        # the same networks at every margin
    noise = np.random.default_rng([20272900+int(seed),FATIGUES.index(float(fatigue))])
    net = engine.Net(2*RING,edges,rng,UNITS,STORED)
    net.order[np.abs(net.target-net.source)==RING] = np.arange(STORED)
    net.tune(noise,24)
    net.gain = (net.gain*float(margin)).astype(np.float32)
    x0,a0 = net.start(noise,TRIALS)
    for t in range(BURN):
        x0,a0 = net.step(x0,a0,net.draw(noise,TRIALS))
    one,two = np.zeros(net.size(TRIALS),np.float32),np.full(net.size(TRIALS),PUSH,np.float32)
    one[:,:RING] = PUSH
    state = {k:[x0.copy(),a0.copy()] for k in ("never","one","both","unrelated")}
    out = {k:dict(first=[],second=[]) for k in ("one","both","unrelated")}
    def agree(xa,xb,side):
        (ia,na),(ib,nb) = net.held(xa),net.held(xb)
        return float((na&nb&(ia==ib))[:,side].sum()/max(na[:,side].sum(),1))
    A,B = slice(0,RING),slice(RING,2*RING)
    flips = 0.
    for t in range(SILENT+LAGS[-1]+1):
        z = net.draw(noise,TRIALS)
        on = t<SILENT
        before = state["never"][0]
        state["never"] = list(net.step(*state["never"],z))
        flips += float((before!=state["never"][0]).mean())/(SILENT+LAGS[-1]+1)
        state["one"] = list(net.step(*state["one"],z,ext=one if on else 0.))
        state["both"] = list(net.step(*state["both"],z,ext=two if on else 0.))
        state["unrelated"] = list(net.step(*state["unrelated"],net.draw(noise,TRIALS)))
        if t==SILENT-1 or t-SILENT+1 in LAGS:
            for k in out:
                out[k]["first"].append(agree(state["never"][0],state[k][0],A))
                out[k]["second"].append(agree(state["never"][0],state[k][0],B))
    i,n = net.held(state["never"][0])
    both_near = n[:,A]&n[:,B]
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
    return dict(silencing=out,counterparts_same=float((both_near&(i[:,A]==i[:,B])).sum()/max(both_near.sum(),1)),
                time_near_a_pattern=float(n.mean()),flip_rate=flips,kept_first_ring=float(net.differ(xa,xb)[:,A].sum(axis=1).mean()))


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    f = FORECAST
    at = 1+LAGS.index(f["lag"])
    table = {}
    for k,v in cells.items():
        s = lambda w,side:np.mean([x["silencing"][w][side] for x in v],axis=0).tolist()
        table[k] = dict(networks=len(v),readings=["last silent step"]+[f"{l} steps after" for l in LAGS],
                        first_side_after_silencing_it=s("one","first"),second_side_while_first_is_silenced=s("one","second"),
                        first_side_after_silencing_both=s("both","first"),first_side_under_unrelated_noise=s("unrelated","first"),
                        **{q:float(np.mean([x[q] for x in v])) for q in ("counterparts_same","time_near_a_pattern","flip_rate","kept_first_ring")})
    cell = lambda m,g:table[f"{m}:{g}"]
    one = lambda m,g:cell(m,g)["first_side_after_silencing_it"][at]
    grid = [(str(m),str(g)) for m in MARGINS for g in FATIGUES]
    checks = dict(summary={f"{m}:{g}":dict(second_side_at_last_silent_step=cell(m,g)["second_side_while_first_is_silenced"][0],restored=one(m,g),
                                           after_both=cell(m,g)["first_side_after_silencing_both"][at],kept=cell(m,g)["kept_first_ring"]) for m,g in grid},
                  cells_with_both=[f"{m}:{g}" for m,g in grid if one(m,g)>=f["restored"] and cell(m,g)["kept_first_ring"]>=f["kept"]])
    wide,wider = ("2.0","3.0"),("6.0","10.0")
    checks["forecast_met"] = dict(
        lost_without_margin=cell("1.0","0.0")["second_side_while_first_is_silenced"][0]<f["lost"],
        restored_with_margin=all(cell(m,"0.0")["second_side_while_first_is_silenced"][0]>=f["held"] and one(m,"0.0")>=f["restored"]
                                 and cell(m,"0.0")["first_side_after_silencing_both"][at]<=f["both_sides"] for m in wide),
        chance_decides_nothing=all(cell(m,"0.0")["kept_first_ring"]<f["decided_below"] for m in wide),
        restored_with_wide_margin=all(cell(m,"0.0")["second_side_while_first_is_silenced"][0]>=f["held"] and one(m,"0.0")>=f["restored"]
                                      and cell(m,"0.0")["first_side_after_silencing_both"][at]<=f["both_sides"] for m in wider),
        never_both=not checks["cells_with_both"])
    return dict(sources=SOURCES,inputs=ids,key="margin on every tuned gain : fatigue",table=table,checks=checks,forecast=FORECAST,
                scope="Two rings of eight self-tuned modules of 256 units and eight patterns, noise 1, ring links 0.3, counterparts linked "
                      "like with like at strength 1. Gains are tuned with both sides present and then multiplied by the margin. "
                      "Agreement is with a copy under the same noise that was never silenced. Four networks of 48 trials per cell; "
                      "the same four networks at every margin.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
