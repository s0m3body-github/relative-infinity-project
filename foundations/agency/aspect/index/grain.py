"""On published wiring, how small a chance difference still decides a large part of the network, and at which link strength?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine,wired

HERE = Path(__file__).parent
NAME = "agency-index-grain-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
DIAGRAMS = ("worm_turned","ciona","macaque71")
SOURCES = {f:sha(HERE/f) for f in ("grain.py","wired.py","engine.py")}
SOURCES.update({f"wiring/{d}.csv":sha(HERE/f"wiring/{d}.csv") for d in DIAGRAMS})
UNITS,STORED,MARGIN,FATIGUE,BURN,EARLY,READ,TRIALS = 128,8,4.,2.5,1024,64,512,16
EVENTS = tuple(64+96*j for j in range(6))
NEAR,FAR = 16,64
# units of the entry module whose noise is replaced, and for how many steps; "all" replaces the noise of every node from the
# event to the reading and gives the ceiling two unrelated histories reach.
SIZES = {"1x1":(1,1),"8x1":(8,1),"128x1":(128,1),"128x8":(128,8),"128x64":(128,64),"all":None}
# living.py: with incoming strength 0.6 per node an 8-step event in one node decided 0.44 to 0.68 of the worm, tadpole,
# larval fly and macaque diagrams when it came under 16 steps before a transition of its node, and still 0.18 to 0.54 when 64
# or more away, a ratio of 1.2 to 3.0 where rings gave 30 and more. Measured and shuffled wiring agreed, and everything stayed
# after the entry node was reset. Open: whether the event matters at all or any difference is amplified, what two unrelated
# histories reach, and whether weaker links bring the timing back. Published weights, measured wiring, fatigue 2.5.
# Written before the run. (1) At strength 0.6 the noise of one unit at one step decides at least 0.1 of what the 8-step
# event of the whole module decides, over all events. (2) Two unrelated histories differ in at least 0.8 of the nodes after
# 512 steps at every strength, and the 8-step event at 0.6 reaches at most 0.8 of that. (3) At strength 0.15 the 8-step event
# near a transition decides at least ten times what one far from it decides; at 0.6 under three times. (4) What the 8-step
# event near a transition decides does not fall as the strength rises from 0.15 to 1.2.
FORECAST = dict(grain=.1,ceiling=.8,below=.8,weak_ratio=10.,strong_ratio=3.)


def run(part):
    name,total,seed = part.split(":")
    count,links,kinds = wired.diagram(name)
    tag = [int(seed),DIAGRAMS.index(name)]
    rng = np.random.default_rng([20275600]+tag)
    noise = np.random.default_rng([20275700]+tag+[int(100*float(total))])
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
    def state(x):
        o = net.overlaps(x)
        i = np.abs(o).argmax(axis=2)
        s = np.sign(np.take_along_axis(o,i[...,None],axis=2)[...,0])
        return i,s,np.abs(o).max(axis=2)>engine.NEAR
    li,ls,_ = state(x)
    moved,near = np.zeros((span,TRIALS),bool),0.
    live = {}
    early,late = (np.zeros((len(SIZES),len(EVENTS),TRIALS)) for k in range(2))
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
                if t==t0+EARLY:
                    early[j,e] = net.differ(x,c[0]).sum(axis=1)
                if t==t0+READ:
                    late[j,e] = net.differ(x,c[0]).sum(axis=1)
            if t==t0+READ:
                del live[t0]
        i,s,n = state(x)
        m = n&((i!=li)|(s!=ls))
        moved[t] = m[rows,entry]
        near += float(n.mean())/span
        li,ls = np.where(n,i,li),np.where(n,s,ls)
    bins = {k:{b:dict(events=0,after_64=0.,after_512=0.,none=0) for b in ("near","between","far")} for k in SIZES}
    for e,t0 in enumerate(EVENTS):
        for r in range(TRIALS):
            nxt = np.flatnonzero(moved[t0:,r])
            wait = int(nxt[0]) if len(nxt) else 10**8
            where = "near" if wait<NEAR else "far" if wait>=FAR else "between"
            for j,k in enumerate(SIZES):
                b = bins[k][where]
                b["events"] += 1
                b["after_64"] += float(early[j,e,r])
                b["after_512"] += float(late[j,e,r])
                b["none"] += int(late[j,e,r]==0)
    return dict(bins=bins,nodes=count,links=len(links),entry_transitions_per_step=float(moved.mean()),time_near_a_pattern=near,
                mean_gain=float(net.gain.mean()))


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {}
    for k,v in cells.items():
        count = v[0]["nodes"]
        row = dict(networks=len(v),nodes=count,steps_with_one_pattern=1/max(float(np.mean([x["entry_transitions_per_step"] for x in v])),1e-9),
                   time_near_a_pattern=float(np.mean([x["time_near_a_pattern"] for x in v])))
        for size in SIZES:
            row[size] = {}
            for b in ("near","between","far","every"):
                pick = ("near","between","far") if b=="every" else (b,)
                n = sum(x["bins"][size][q]["events"] for x in v for q in pick)
                tot = lambda f:sum(x["bins"][size][q][f] for x in v for q in pick)
                row[size][b] = dict(events=n,after_64=tot("after_64")/n/count if n else None,after_512=tot("after_512")/n/count if n else None,
                                    share_of_events_deciding_nothing=tot("none")/n if n else None)
        table[k] = row
    f = FORECAST
    get = lambda k,size,b:table[k][size][b]["after_512"] if k in table and table[k][size][b]["events"]>=20 else None
    ratio = lambda a,b:a/max(b,1e-9) if a is not None and b is not None else None
    grain = {k:ratio(get(k,"1x1","every"),get(k,"128x8","every")) for k in table}
    ceiling = {k:get(k,"all","every") for k in table}
    below = {k:ratio(get(k,"128x8","every"),get(k,"all","every")) for k in table}
    timing = {k:ratio(get(k,"128x8","near"),get(k,"128x8","far")) for k in table}
    near = {k:get(k,"128x8","near") for k in table}
    at = lambda d,s:[v for k,v in d.items() if k.split(":")[1]==s and v is not None]
    rise = {}
    for name in DIAGRAMS:
        seq = [near[k] for k in sorted((k for k in near if k.startswith(name+":")),key=lambda k:float(k.split(":")[1]))]
        rise[name] = None if None in seq or len(seq)<2 else bool(all(b>=a-.03 for a,b in zip(seq,seq[1:])))
    checks = dict(one_unit_one_step_over_the_event=grain,unrelated_histories=ceiling,event_over_unrelated=below,near_over_far=timing,
                  decided_near_a_transition=near)
    checks["forecast_met"] = dict(
        one_unit_is_enough=bool(at(grain,"0.6")) and all(v>=f["grain"] for v in at(grain,"0.6")),
        ceiling=bool(ceiling) and all(v is not None and v>=f["ceiling"] for v in ceiling.values()) and all(v<=f["below"] for v in at(below,"0.6")),
        weak_links_bring_the_timing_back=bool(at(timing,"0.15")) and all(v>=f["weak_ratio"] for v in at(timing,"0.15"))
            and all(v<f["strong_ratio"] for v in at(timing,"0.6")),
        does_not_fall_with_strength=bool(rise) and all(v is True for v in rise.values()))
    return dict(sources=SOURCES,inputs=ids,key="diagram : incoming strength per node",table=table,checks=checks,forecast=FORECAST,
                scope="Measured wiring with published weights; every node one self-tuned module of 128 units and eight patterns, noise "
                      "1, fatigue 2.5, gains tuned and multiplied by 4. Sizes: units of the entry node whose noise is replaced x steps; "
                      "'all' replaces all noise of every node from the event on. Values are shares of all nodes holding another pattern "
                      "64 and 512 steps after the event began. Six networks per cell, 16 entries each and six events. Bins with fewer "
                      "than 20 events are left out of the checks. A caricature, as in wired.py.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
