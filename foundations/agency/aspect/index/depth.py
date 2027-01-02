"""On published wiring, what one chance difference decides as links or gains are weakened after awake tuning, and without loops."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine,wired

HERE = Path(__file__).parent
NAME = "agency-index-depth-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
DIAGRAMS = ("worm_turned","ciona","macaque71")
SOURCES = {f:sha(HERE/f) for f in ("depth.py","wired.py","engine.py")}
SOURCES.update({f"wiring/{d}.csv":sha(HERE/f"wiring/{d}.csv") for d in DIAGRAMS})
UNITS,STORED,TOTAL,MARGIN,FATIGUE,BURN,READ,TRIALS = 128,8,.6,4.,2.5,1024,512,32
EVENTS = tuple(64*j for j in range(1,13))
SIZES = {"1x1":(1,1),"128x8":(128,8),"all":None}
FACTORS = (1.,.85,.7,.5,.3)
# States as in silence.py and linked_states.py: gains are tuned awake and frozen, then a state scales something. "links"
# scales every link between nodes, "gain" scales every unit's gain (its whole input from inside and outside the node).
# "forward" is the awake network with every link removed that runs against a random order of the nodes, so that no closed
# path between nodes is left; the remaining links of a node share the same total strength.
# spark.py and ignite.py: awake at total strength 0.6 the noise of one unit at one step decides anything in 0.006 to 0.009 of
# cases and an 8-step event of a module in 0.55 to 0.78; either then reaches what unrelated histories reach (0.59 to 0.66).
# There the gains were tuned anew at every strength. The measure here is the mean share of nodes holding another pattern
# 512 steps after a difference, over all differences, which is the chance of deciding anything times the reach.
# Written before the run, all on the 8-step event. (1) In each diagram the measure does not rise by more than 0.02 from one
# factor to the next weaker one, for links and for gain. (2) With links halved it is below half its awake value. (3) At
# factor 0.5 a weakened gain leaves less than weakened links. (4) Without loops between nodes it is at most half the awake
# value. (5) Awake, at least 0.15 of the nodes differ in under 0.2 of unrelated histories: the ceiling near 0.65 comes
# from nodes that are pinned, and not from all nodes agreeing part of the time.
FORECAST = dict(slack=.02,sedated=.5,forward=.5,pinned=.15)


def run(part):
    name,state,factor,seed = part.split(":")
    factor = float(factor)
    count,links,kinds = wired.diagram(name)
    tag = [int(seed),DIAGRAMS.index(name)]
    rng = np.random.default_rng([20276000]+tag)
    noise = np.random.default_rng([20276100]+tag+[("links","gain","forward").index(state),int(100*factor)])
    if state=="forward":
        rank = rng.permutation(count)
        links = [(t,s,w) for t,s,w in links if rank[s]<rank[t]]
    got,sends = np.zeros(count),np.zeros(count,bool)
    for t,s,w in links:
        got[t] += w
        sends[s] = True
    engine.FATIGUE = FATIGUE
    net = engine.Net(count,[(t,s,TOTAL*w/got[t]) for t,s,w in links],rng,UNITS,STORED)
    net.tune(noise,16)
    net.gain = (net.gain*MARGIN).astype(np.float32)
    if state=="links":
        net.strength = (net.strength*factor).astype(np.float32)
    if state=="gain":
        net.gain = (net.gain*factor).astype(np.float32)
    span = EVENTS[-1]+READ+1
    rows = np.arange(TRIALS)
    entry = rng.choice(np.flatnonzero(sends&(got>0)),size=TRIALS)
    x,a = net.start(noise,TRIALS)
    for t in range(BURN):
        x,a = net.step(x,a,net.draw(noise,TRIALS))
    live,near,moves = {},0.,0.
    last = net.held(x)[0]
    out = np.zeros((len(SIZES),len(EVENTS),TRIALS))
    each = np.zeros(count)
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
                if t==t0+READ:
                    d = net.differ(x,c[0])
                    out[j,e] = d.sum(axis=1)
                    if size is None:
                        each += d.mean(axis=0)/len(EVENTS)
            if t==t0+READ:
                del live[t0]
        i,n = net.held(x)
        moves += float((n&(i!=last)).mean())/span
        near += float(n.mean())/span
        last = np.where(n,i,last)
    return dict(nodes=count,links=len(links),time_near_a_pattern=near,changes_of_pattern_per_node_and_step=moves,
                mean_gain=float(net.gain.mean()),unrelated_by_node=np.round(each,4).tolist(),decided={k:out[j].astype(int).ravel().tolist() for j,k in enumerate(SIZES)})


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {}
    for k,v in cells.items():
        count = v[0]["nodes"]
        row = dict(networks=len(v),nodes=count,links=v[0]["links"],
                   **{q:float(np.mean([x[q] for x in v])) for q in ("time_near_a_pattern","changes_of_pattern_per_node_and_step")})
        top = float(np.concatenate([np.array(x["decided"]["all"]) for x in v]).mean()/count)
        row["unrelated_histories"] = top
        node = np.mean([x["unrelated_by_node"] for x in v],axis=0) if len({x["links"] for x in v})==1 and k.split(":")[1]!="forward" else np.concatenate([x["unrelated_by_node"] for x in v])
        row["nodes_by_share_of_unrelated_histories_differing"] = (np.histogram(node,bins=[0,.2,.4,.6,.8,1.01])[0]/len(node)).tolist()
        for size in ("1x1","128x8"):
            d = np.concatenate([np.array(x["decided"][size]) for x in v])/count
            some = d>0
            row[size] = dict(differences=int(len(d)),deciding_anything=float(some.mean()),
                             decided_when_anything=float(d[some].mean()) if some.any() else None,mean_decided=float(d.mean()),
                             between_one_node_and_half_the_ceiling=float((some&(d<top/2)).mean()))
        table[k] = row
    f = FORECAST
    m = lambda k:table[k]["128x8"]["mean_decided"] if k in table else None
    awake = {n:m(f"{n}:links:1.0") for n in DIAGRAMS}
    ladder = {f"{n}:{s}":[m(f"{n}:{s}:{q}") if q<1 else awake[n] for q in FACTORS] for n in DIAGRAMS for s in ("links","gain")}
    full = {k:v for k,v in ladder.items() if None not in v}
    checks = dict(mean_decided_by_factor=ladder,factors=list(FACTORS),
                  forward_over_awake={n:m(f"{n}:forward:1.0")/max(awake[n],1e-9) for n in DIAGRAMS if awake[n] and m(f"{n}:forward:1.0") is not None},
                  one_unit_one_step_by_factor={f"{n}:{s}":[(table[k]["1x1"]["mean_decided"] if k in table else None)
                      for k in [f"{n}:links:1.0" if q==1 else f"{n}:{s}:{q}" for q in FACTORS]] for n in DIAGRAMS for s in ("links","gain")})
    pinned = {n:table[f"{n}:links:1.0"]["nodes_by_share_of_unrelated_histories_differing"][0] for n in DIAGRAMS if f"{n}:links:1.0" in table}
    checks["awake_nodes_differing_in_under_0_2"] = pinned
    at = lambda n,s:full[f"{n}:{s}"][FACTORS.index(.5)] if f"{n}:{s}" in full else None
    checks["forecast_met"] = dict(
        falls_with_the_factor=len(full)==len(ladder) and all(b<=a+f["slack"] for v in full.values() for a,b in zip(v,v[1:])),
        halved_links_below_half=all(at(n,"links") is not None and at(n,"links")<f["sedated"]*awake[n] for n in DIAGRAMS),
        gain_below_links=all(at(n,"gain") is not None and at(n,"links") is not None and at(n,"gain")<at(n,"links") for n in DIAGRAMS),
        pinned_nodes=len(pinned)==len(DIAGRAMS) and all(v>=f["pinned"] for v in pinned.values()),
        no_loops_at_most_half=len(checks["forward_over_awake"])==len(DIAGRAMS) and all(v<=f["forward"] for v in checks["forward_over_awake"].values()))
    return dict(sources=SOURCES,inputs=ids,key="diagram : what is scaled : factor",table=table,checks=checks,forecast=FORECAST,
                scope="Measured wiring with published weights, total incoming strength 0.6; every node one self-tuned module of 128 "
                      "units and eight patterns, noise 1, fatigue 2.5, gains tuned awake, multiplied by 4 and frozen. Mean decided: "
                      "share of all nodes holding another pattern 512 steps after a difference, over all differences. Four networks "
                      "per cell, 32 entries each and twelve differences of each size. A caricature, as in wired.py; the states are "
                      "parameter changes and no model of a drug.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
