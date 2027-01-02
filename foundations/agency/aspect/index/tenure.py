"""On published wiring, how long does content decided by one chance difference stay held, as the link strength grows?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine,wired

HERE = Path(__file__).parent
NAME = "agency-index-tenure-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
DIAGRAMS = ("worm_turned","ciona","macaque71")
STRENGTHS = (.3,.6,.9,1.2,1.8,2.4)
SOURCES = {f:sha(HERE/f) for f in ("tenure.py","wired.py","engine.py")}
SOURCES.update({f"wiring/{d}.csv":sha(HERE/f"wiring/{d}.csv") for d in DIAGRAMS})
UNITS,STORED,MARGIN,FATIGUE,BURN,FIRST,READ,TRIALS = 128,8,4.,2.5,1024,64,1024,32
EVENTS = tuple(128*j for j in range(1,9))
SIZES = {"1x1":(1,1),"128x8":(128,8),"all":None}
# grain.py, ignite.py, spark.py: with stronger links a chance difference decides anything more often (one unit at one step
# 0.001 at strength 0.3, 0.007 at 0.6, 0.013 at 0.9) and then reaches what unrelated histories reach, while a node keeps one
# pattern for a shorter time (115 to 370 steps at 0.3, about 40 at 0.6, 12 at 1.2). Deciding and holding pull apart. The
# measure here joins them: a node counts from step 64 after the difference if the changed copy then holds another pattern
# than the unchanged one, and for as long as the changed copy keeps that pattern without leaving it and the two copies still
# differ there. Tenure is the number of such node-steps up to step 1,024, averaged over all differences, also those that
# decide nothing. It is the held content one open bit decides, in nodes times steps.
# Written before the run. (1) For the 8-step event the tenure has its largest value at a strength inside the range, and that
# value is at least 1.5 times the values at 0.3 and at 2.4, in each diagram. (2) The same for the one-unit one-step
# difference wherever it decides anything at least ten times at its best strength. (3) The best strength of the 8-step event
# is the same or a neighbouring one in the three diagrams. (4) When something is decided, the time a decided node stays held
# falls from each strength to the next.
FORECAST = dict(peak=1.5,hits=10)


def run(part):
    name,total,seed = part.split(":")
    count,links,kinds = wired.diagram(name)
    tag = [int(seed),DIAGRAMS.index(name)]
    rng = np.random.default_rng([20276200]+tag)
    noise = np.random.default_rng([20276300]+tag+[int(100*float(total))])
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
    live,near,moves = {},0.,0.
    last = net.held(x)[0]
    first,tenure,late = (np.zeros((len(SIZES),len(EVENTS),TRIALS)) for k in range(3))
    for t in range(span):
        z = net.draw(noise,TRIALS)
        other = net.draw(noise,TRIALS)
        if t in EVENTS:
            live[t] = [dict(x=x.copy(),a=a.copy()) for k in SIZES]
        x,a = net.step(x,a,z)
        ix,nx = net.held(x)
        for t0 in list(live):
            e = EVENTS.index(t0)
            for j,(c,size) in enumerate(zip(live[t0],SIZES.values())):
                zk = z
                if size is None:
                    zk = other
                elif t<t0+size[1]:
                    zk = z.copy()
                    zk[rows,entry,:size[0]] = other[rows,entry,:size[0]]
                c["x"],c["a"] = net.step(c["x"],c["a"],zk)
                if t<t0+FIRST:
                    continue
                ic,nc = net.held(c["x"])
                differ = nx&nc&(ix!=ic)
                if t==t0+FIRST:
                    c["mask"],c["index"] = differ,ic
                    first[j,e] = differ.sum(axis=1)
                else:
                    c["mask"] = c["mask"]&~(nc&(ic!=c["index"]))
                tenure[j,e] += (c["mask"]&differ).sum(axis=1)
                if t==t0+READ:
                    late[j,e] = differ.sum(axis=1)
            if t==t0+READ:
                del live[t0]
        moves += float((nx&(ix!=last)).mean())/span
        near += float(nx.mean())/span
        last = np.where(nx,ix,last)
    flat = lambda q:{k:q[j].astype(int).ravel().tolist() for j,k in enumerate(SIZES)}
    return dict(nodes=count,time_near_a_pattern=near,changes_of_pattern_per_node_and_step=moves,mean_gain=float(net.gain.mean()),
                decided_after_64=flat(first),node_steps_held=flat(tenure),decided_after_1024=flat(late))


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {}
    for k,v in cells.items():
        count = v[0]["nodes"]
        row = dict(networks=len(v),nodes=count,**{q:float(np.mean([x[q] for x in v])) for q in ("time_near_a_pattern","changes_of_pattern_per_node_and_step")})
        for size in SIZES:
            get = lambda q:np.concatenate([np.array(x[q][size]) for x in v]).astype(float)
            d,ten,end = get("decided_after_64"),get("node_steps_held"),get("decided_after_1024")
            some = d>0
            row[size] = dict(differences=int(len(d)),deciding_by_step_64=int(some.sum()),share_deciding_by_step_64=float(some.mean()),
                             nodes_decided_at_64_when_any=float(d[some].mean()) if some.any() else None,
                             steps_a_decided_node_stays_held=float(ten[some].sum()/d[some].sum()) if some.any() else None,
                             tenure_node_steps=float(ten.mean()),tenure_per_node=float(ten.mean()/count),
                             share_decided_after_1024=float(end.mean()/count))
        table[k] = row
    f = FORECAST
    strength = lambda k:float(k.split(":")[1])
    seq = lambda n,size,q:[table[k][size][q] for k in sorted((k for k in table if k.startswith(n+":")),key=strength)]
    peak,best = {},{}
    for n in DIAGRAMS:
        for size in ("128x8","1x1"):
            v = seq(n,size,"tenure_node_steps")
            if len(v)!=len(STRENGTHS):
                continue
            j = int(np.argmax(v))
            hits = seq(n,size,"deciding_by_step_64")[j]
            best[f"{n}:{size}"] = dict(strength=STRENGTHS[j],tenure_node_steps=v[j],over_weakest=v[j]/max(v[0],1e-9),over_strongest=v[j]/max(v[-1],1e-9),
                                       deciding=hits)
            peak[f"{n}:{size}"] = bool(0<j<len(v)-1 and v[j]>=f["peak"]*v[0] and v[j]>=f["peak"]*v[-1])
    where = [STRENGTHS.index(best[f"{n}:128x8"]["strength"]) for n in DIAGRAMS if f"{n}:128x8" in best]
    stay = {n:seq(n,"128x8","steps_a_decided_node_stays_held") for n in DIAGRAMS}
    one = {k:v for k,v in peak.items() if k.endswith(":1x1") and best[k]["deciding"]>=f["hits"]}
    checks = dict(best_strength=best,steps_a_decided_node_stays_held=stay,strengths=list(STRENGTHS),
                  tenure_node_steps={f"{n}:{size}":seq(n,size,"tenure_node_steps") for n in DIAGRAMS for size in ("1x1","128x8","all")})
    checks["forecast_met"] = dict(
        interior_maximum=len(where)==len(DIAGRAMS) and all(peak[f"{n}:128x8"] for n in DIAGRAMS),
        interior_maximum_for_one_unit=bool(one) and all(one.values()),
        same_best_strength=len(where)==len(DIAGRAMS) and max(where)-min(where)<=1,
        held_time_falls=all(None not in v and len(v)==len(STRENGTHS) and all(b<a for a,b in zip(v,v[1:])) for v in stay.values()))
    return dict(sources=SOURCES,inputs=ids,key="diagram : incoming strength per node",table=table,checks=checks,forecast=FORECAST,
                scope="Measured wiring with published weights; every node one self-tuned module of 128 units and eight patterns, noise "
                      "1, fatigue 2.5, gains tuned at each strength and multiplied by 4. A node counts from step 64 after a difference "
                      "if the changed copy holds another pattern than the unchanged one, for as long as the changed copy has not held "
                      "a third pattern and the copies differ there; summed to step 1,024. Four networks per cell, 32 entries each and "
                      "eight differences of each size; 'all' replaces all noise from the difference on. A caricature, as in wired.py.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
