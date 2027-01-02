"""Follow the free side step by step while its counterpart is silenced, to find why it gives way."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine

HERE = Path(__file__).parent
NAME = "agency-index-trace-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("trace.py","engine.py")}
RING,UNITS,STORED,LINK,CROSS,BURN,TRIALS,SILENT = 8,256,8,.3,1.,1024,48,64
MARKS = (1,2,4,8,16,32,64)
KINDS = ("scramble","zero","no_ring","uncoupled")
MARGINS = (2.,8.)
# restore.py: the silenced side takes up the pattern of the free side, and the free side gives way during the silence (it
# keeps the pattern of the undisturbed copy in 0.11 to 0.50 of cases), although a scrambled counterpart should send only
# about a fifth of the field that holds a pattern. Gains are tuned with the counterparts apart, no fatigue.
# scramble: the silenced units get a fresh random state at every step. zero: they send nothing. no_ring: scramble, on a
# network without the ring links inside each side. uncoupled: scramble, with the links between counterparts removed after
# the tuning.
# Written before the run. (0) uncoupled: the free side is the undisturbed copy to the last unit, a check of the code.
# (1) zero: at margin 8 the free side keeps the pattern in at least 0.9 of cases at the last silent step, so it is the
# scrambled input and not the missing support that moves it. (2) scramble: the free side still agrees in at least 0.9 after
# the first silent step and loses the pattern gradually. (3) no_ring: the free side keeps more than with the ring.
FORECAST = dict(zero=.9,first_step=.9)
SCRAMBLE = np.random.default_rng(20273900)


def run(part):
    kind,margin,seed = part.split(":")
    engine.FATIGUE = 0.
    ring = [(a,(a-1)%RING,LINK) for a in range(RING)]+[(RING+a,RING+(a-1)%RING,LINK) for a in range(RING)]
    pairs = [(a,RING+a,CROSS) for a in range(RING)]+[(RING+a,a,CROSS) for a in range(RING)]
    rng = np.random.default_rng([20274000+int(seed)])
    noise = np.random.default_rng([20274100+int(seed),int(kind=="no_ring")])
    net = engine.Net(2*RING,pairs+([] if kind=="no_ring" else ring),rng,UNITS,STORED)
    cross = np.abs(net.target-net.source)==RING
    net.order[cross] = np.arange(STORED)
    net.strength[cross] = 0.
    net.tune(noise,24)
    net.strength[cross] = CROSS
    net.gain = (net.gain*float(margin)).astype(np.float32)
    A,B = slice(0,RING),slice(RING,2*RING)
    x,a = net.start(noise,TRIALS)
    for t in range(BURN):
        x,a = net.step(x,a,net.draw(noise,TRIALS))
    if kind=="uncoupled":
        net.strength[cross] = 0.
    start = np.abs(net.overlaps(x))
    xs,as_ = x.copy(),a.copy()
    out = dict(agreement=[],units_differing=[],overlap_with_own_pattern=[],largest_overlap=[],second_largest_overlap=[])
    for t in range(1,SILENT+1):
        z = net.draw(noise,TRIALS)
        x,a = net.step(x,a,z)
        xs,as_ = net.step(xs,as_,z)
        xs[:,A] = 0. if kind=="zero" else SCRAMBLE.choice((-1.,1.),size=xs[:,A].shape).astype(np.float32)
        if t in MARKS:
            (ia,na),(ib,nb) = net.held(x),net.held(xs)
            o = np.abs(net.overlaps(xs))[:,B]
            own = np.take_along_axis(o,ia[:,B,None],axis=2)[...,0]
            top = np.sort(o,axis=2)
            out["agreement"].append(float((na&nb&(ia==ib))[:,B].sum()/max(na[:,B].sum(),1)))
            out["units_differing"].append(float((x[:,B]!=xs[:,B]).mean()))
            out["overlap_with_own_pattern"].append(float(own.mean()))
            out["largest_overlap"].append(float(top[...,-1].mean()))
            out["second_largest_overlap"].append(float(top[...,-2].mean()))
    srt = np.sort(start,axis=2)
    return dict(trace=out,before=dict(largest_overlap=float(srt[...,-1].mean()),second_largest_overlap=float(srt[...,-2].mean()),
                                      near_a_pattern=float(net.held(x)[1].mean())),mean_gain=float(net.gain.mean()))


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {k:dict(networks=len(v),silent_steps=list(MARKS),**{q:np.mean([x["trace"][q] for x in v],axis=0).tolist() for q in v[0]["trace"]},
                    before={q:float(np.mean([x["before"][q] for x in v])) for q in v[0]["before"]},mean_gain=float(np.mean([x["mean_gain"] for x in v])))
             for k,v in cells.items()}
    f = FORECAST
    last = lambda k:table[k]["agreement"][-1]
    checks = dict(agreement_at_last_silent_step={k:last(k) for k in table},agreement_after_first_step={k:v["agreement"][0] for k,v in table.items()},
                  units_differing_uncoupled=max(max(table[f"uncoupled:{m}"]["units_differing"]) for m in MARGINS))
    checks["forecast_met"] = dict(zero=checks["units_differing_uncoupled"]==0,sends_nothing_keeps=last("zero:8.0")>=f["zero"],
                                  gradual=all(table[f"scramble:{m}"]["agreement"][0]>=f["first_step"] for m in MARGINS),
                                  ring_hurts=all(last(f"no_ring:{m}")>last(f"scramble:{m}") for m in MARGINS))
    return dict(sources=SOURCES,inputs=ids,key="kind of silence : margin on every tuned gain",table=table,checks=checks,forecast=FORECAST,
                scope="Two rings of eight self-tuned modules of 256 units and eight patterns, noise 1, no fatigue, counterparts linked like "
                      "with like at strength 1, gains tuned with the counterparts apart. All readings are on the free side during the 64 "
                      "silent steps of the other. Overlap is the share of units agreeing with a stored pattern, minus those disagreeing.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
