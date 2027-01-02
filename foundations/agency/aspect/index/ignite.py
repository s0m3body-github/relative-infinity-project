"""On published wiring, is a decision all or nothing, and how does the chance that one unit starts it grow with link strength?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine,wired

HERE = Path(__file__).parent
NAME = "agency-index-ignite-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
DIAGRAMS = ("worm_turned","ciona","macaque71")
SOURCES = {f:sha(HERE/f) for f in ("ignite.py","wired.py","engine.py")}
SOURCES.update({f"wiring/{d}.csv":sha(HERE/f"wiring/{d}.csv") for d in DIAGRAMS})
UNITS,STORED,MARGIN,FATIGUE,BURN,READ,TRIALS = 128,8,4.,2.5,1024,2048,32
EVENTS = (64,576,1088)
MARKS = (64,512,2048)
SIZES = {"1x1":(1,1),"128x8":(128,8),"all":None}
# grain.py: at incoming strength 0.6 and 1.2 the mean over events that decided anything equalled the share two unrelated
# histories reach (0.53 to 0.65 against 0.60 to 0.64) for every size of difference from one unit at one step to 64 steps of
# a module; only the share of events deciding anything changed (0.005 to 0.016 up to 0.84 to 0.97). At 0.15 and 0.3 two
# unrelated histories differed in only 0.10 to 0.17 of the nodes after 512 steps. Here every event is kept singly and read
# 64, 512 and 2,048 steps after it began.
# Written before the run. (1) At strengths 0.5 and above, at most 0.2 of the 8-step events end, after 2,048 steps, between
# one node and half the ceiling of their cell: a decision is all or nothing. (2) After 2,048 steps two unrelated histories
# differ in at least 0.4 of the nodes at strength 0.3: the low ceiling at weak links was the reading time. (3) The share of
# one-unit one-step differences that decide anything after 2,048 steps rises from 0.3 to 0.9 without falling by more than
# 0.005 between neighbouring strengths, and at 0.45 to 0.55 no jump: the value at 0.5 lies between those at 0.4 and 0.6.
FORECAST = dict(between=.2,ceiling=.4,slack=.005)


def run(part):
    name,total,seed = part.split(":")
    count,links,kinds = wired.diagram(name)
    tag = [int(seed),DIAGRAMS.index(name)]
    rng = np.random.default_rng([20275800]+tag)
    noise = np.random.default_rng([20275900]+tag+[int(100*float(total))])
    got,sends = np.zeros(count),np.zeros(count,bool)
    for t,s,w in links:
        got[t] += w
        sends[s] = True
    engine.FATIGUE = FATIGUE
    net = engine.Net(count,[(t,s,float(total)*w/got[t]) for t,s,w in links],rng,UNITS,STORED)
    net.tune(noise,16)
    net.gain = (net.gain*MARGIN).astype(np.float32)
    span = EVENTS[-1]+READ+1
    rows = np.arange(TRIALS)
    entry = rng.choice(np.flatnonzero(sends&(got>0)),size=TRIALS)
    x,a = net.start(noise,TRIALS)
    for t in range(BURN):
        x,a = net.step(x,a,net.draw(noise,TRIALS))
    live,near = {},0.
    out = np.zeros((len(SIZES),len(MARKS),len(EVENTS),TRIALS))
    for t in range(span):
        z = net.draw(noise,TRIALS)
        other = net.draw(noise,TRIALS)
        if t in EVENTS:
            live[t] = [[x.copy(),a.copy()] for k in SIZES]
        x,a = net.step(x,a,z)
        for t0 in list(live):
            e = EVENTS.index(t0)
            for j,(c,size) in enumerate(zip(live[t0],SIZES.values())):
                zk = z
                if size is None:
                    zk = other
                elif t<t0+size[1]:
                    zk = z.copy()
                    zk[rows,entry,:size[0]] = other[rows,entry,:size[0]]
                c[0],c[1] = net.step(c[0],c[1],zk)
                if t-t0 in MARKS:
                    out[j,MARKS.index(t-t0),e] = net.differ(x,c[0]).sum(axis=1)
            if t==t0+READ:
                del live[t0]
        near += float(net.held(x)[1].mean())/span
    return dict(nodes=count,time_near_a_pattern=near,mean_gain=float(net.gain.mean()),
                decided={k:{str(m):out[j,i].astype(int).ravel().tolist() for i,m in enumerate(MARKS)} for j,k in enumerate(SIZES)})


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {}
    for k,v in cells.items():
        count = v[0]["nodes"]
        row = dict(networks=len(v),nodes=count,time_near_a_pattern=float(np.mean([x["time_near_a_pattern"] for x in v])))
        for m in MARKS:
            get = lambda size:np.concatenate([np.array(x["decided"][size][str(m)]) for x in v])/count
            top = float(get("all").mean())
            row[f"after_{m}"] = dict(unrelated_histories=top)
            for size in ("1x1","128x8"):
                d = get(size)
                some = d>0
                row[f"after_{m}"][size] = dict(events=int(len(d)),deciding_anything=float(some.mean()),
                    decided_when_anything=float(d[some].mean()) if some.any() else None,
                    between_one_node_and_half_the_ceiling=float((some&(d<top/2)).mean()),
                    histogram_over_the_ceiling=np.histogram(d/max(top,1e-9),bins=[0,1e-9,.25,.5,.75,1.,1.25,99])[0].tolist())
        table[k] = row
    f = FORECAST
    last = f"after_{MARKS[-1]}"
    strength = lambda k:float(k.split(":")[1])
    between = {k:v[last]["128x8"]["between_one_node_and_half_the_ceiling"] for k,v in table.items() if strength(k)>=.5}
    ceiling = {k:v[last]["unrelated_histories"] for k,v in table.items() if strength(k)==.3}
    start = {k:v[last]["1x1"]["deciding_anything"] for k,v in table.items()}
    smooth = {}
    for name in DIAGRAMS:
        seq = [start[k] for k in sorted((k for k in start if k.startswith(name+":")),key=strength)]
        mid = {strength(k):start[k] for k in start if k.startswith(name+":")}
        smooth[name] = bool(len(seq)>1 and all(b>=a-f["slack"] for a,b in zip(seq,seq[1:]))
                            and all(s in mid for s in (.4,.5,.6)) and mid[.4]-f["slack"]<=mid[.5]<=mid[.6]+f["slack"])
    checks = dict(eight_step_events_between=between,unrelated_histories_at_0_3=ceiling,one_unit_one_step_deciding_anything=start)
    checks["forecast_met"] = dict(all_or_nothing=bool(between) and all(v<=f["between"] for v in between.values()),
                                  ceiling_was_the_reading_time=bool(ceiling) and all(v>=f["ceiling"] for v in ceiling.values()),
                                  rises_without_a_jump=all(smooth.values()))
    return dict(sources=SOURCES,inputs=ids,key="diagram : incoming strength per node",table=table,checks=checks,forecast=FORECAST,
                scope="Measured wiring with published weights; every node one self-tuned module of 128 units and eight patterns, noise "
                      "1, fatigue 2.5, gains tuned and multiplied by 4. Shares of all nodes holding another pattern 64, 512 and 2,048 "
                      "steps after a difference began: the noise of one unit at one step, of the whole entry module for 8 steps, and of "
                      "every node from then on (unrelated histories). Four networks per cell, 32 entries each and three events. "
                      "Histogram bins: nothing, then up to 0.25, 0.5, 0.75, 1, 1.25 and above of the cell's unrelated-history mean. "
                      "A caricature, as in wired.py.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
