"""On published wiring diagrams, does one chance event near a transition decide a large part of the network?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine,wired

HERE = Path(__file__).parent
NAME = "agency-index-living-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
DIAGRAMS = ("worm_turned","ciona","fly_larva","macaque71")
SOURCES = {f:sha(HERE/f) for f in ("living.py","wired.py","engine.py")}
SOURCES.update({f"wiring/{d}.csv":sha(HERE/f"wiring/{d}.csv") for d in DIAGRAMS})
UNITS,STORED,TOTAL,MARGIN,BURN,EVENT,RESET,READ = 128,8,.6,4.,1024,8,64,512
EVENTS = tuple(64+96*j for j in range(6))
TRIALS = {"fly_larva":8}
NEAR,FAR = 16,64
WEIGHTS = ("published","equal")
KINDS = ("real","shuffled")
# cascade.py: in rings with one extra random link per module, margin 4 and fatigue 2.5, an 8-step event in one module decided
# 0.19 to 0.46 of 16 to 128 modules when it came under 16 steps before a transition of that module, 0.002 to 0.010 when 64
# or more away, and the decision stayed after the entry module was reset. Here the wiring is a published diagram. Every node
# is one self-tuned module of 128 units and eight patterns, a caricature as in wired.py. The links a node receives share a
# total strength of 0.6, in proportion to the published weights or equally. shuffled: targets exchanged at random. Each trial
# has its own entry node, drawn among the nodes that send and receive at least one link.
# Written before the run. (1) In every measured diagram with published weights an event under 16 steps from a transition of
# its entry node decides at least ten times what one 64 steps or more away decides, where both have 20 events. (2) It decides
# at least 0.1 of the nodes in the larval fly and the macaque. (3) Equal shares decide at least 1.5 times what the published
# weights decide, because more nodes then have inputs of equal strength. (4) Measured and shuffled wiring differ by less than
# a factor of two. (5) At least 0.8 of what is decided is kept after the reset of the entry node.
FORECAST = dict(near_over_far=10.,share=.1,equal_over_published=1.5,shuffled=2.,kept=.8)


def run(part):
    name,kind,weights,fatigue,seed = part.split(":")
    count,links,kinds = wired.diagram(name)
    tag = [int(seed),DIAGRAMS.index(name),KINDS.index(kind),WEIGHTS.index(weights)]
    rng = np.random.default_rng([20275400]+tag[:3])
    noise = np.random.default_rng([20275500]+tag+[int(100*float(fatigue))])
    links = wired.variant(count,links,kind,rng)
    if weights=="equal":
        links = [(t,s,1.) for t,s,w in links]
    got,sends = np.zeros(count),np.zeros(count,bool)
    for t,s,w in links:
        got[t] += w
        sends[s] = True
    engine.FATIGUE = float(fatigue)
    net = engine.Net(count,[(t,s,TOTAL*w/got[t]) for t,s,w in links],rng,UNITS,STORED)
    net.tune(noise,16)
    net.gain = (net.gain*MARGIN).astype(np.float32)
    trials,span = TRIALS.get(name,24),EVENTS[-1]+READ+1
    rows = np.arange(trials)
    entry = rng.choice(np.flatnonzero(sends&(got>0)),size=trials)
    x,a = net.start(noise,trials)
    for t in range(BURN):
        x,a = net.step(x,a,net.draw(noise,trials))
    def state(x):
        o = net.overlaps(x)
        i = np.abs(o).argmax(axis=2)
        s = np.sign(np.take_along_axis(o,i[...,None],axis=2)[...,0])
        return i,s,np.abs(o).max(axis=2)>engine.NEAR
    li,ls,_ = state(x)
    moved,rate,near = np.zeros((span,trials),bool),0.,0.
    live = {}
    decided,kept,spread = (np.zeros((len(EVENTS),trials)) for k in range(3))
    for t in range(span):
        z = net.draw(noise,trials)
        other = noise.standard_normal((trials,UNITS),dtype=np.float32)
        if t in EVENTS:
            live[t] = [[x.copy(),a.copy()]]
        x,a = net.step(x,a,z)
        for t0 in list(live):
            for j,c in enumerate(live[t0]):
                zk = z
                if j==0 and t<t0+EVENT:
                    zk = z.copy()
                    zk[rows,entry] = other
                c[0],c[1] = net.step(c[0],c[1],zk)
            e = EVENTS.index(t0)
            if t==t0+RESET:
                spread[e] = net.differ(x,live[t0][0][0]).sum(axis=1)
                c = [live[t0][0][0].copy(),live[t0][0][1].copy()]
                c[0][rows,entry],c[1][rows,entry] = x[rows,entry],a[rows,entry]
                live[t0].append(c)
            if t==t0+READ:
                decided[e] = net.differ(x,live[t0][0][0]).sum(axis=1)
                kept[e] = net.differ(x,live[t0][1][0]).sum(axis=1)
                del live[t0]
        i,s,n = state(x)
        m = n&((i!=li)|(s!=ls))
        moved[t] = m[rows,entry]
        rate += float(m.sum(axis=1).mean())/span
        near += float(n.mean())/span
        li,ls = np.where(n,i,li),np.where(n,s,ls)
    bins = {k:dict(events=0,decided=0.,kept=0.,differing_at_the_reset=0.) for k in ("near","between","far")}
    for j,t0 in enumerate(EVENTS):
        for r in range(trials):
            nxt = np.flatnonzero(moved[t0:,r])
            wait = int(nxt[0]) if len(nxt) else 10**8
            b = bins["near" if wait<NEAR else "far" if wait>=FAR else "between"]
            b["events"] += 1
            b["decided"] += float(decided[j,r])
            b["kept"] += float(kept[j,r])
            b["differing_at_the_reset"] += float(spread[j,r])
    drives,closed = engine.on_closed_path(count,[(t,s) for t,s,w in links])
    return dict(bins=bins,nodes=count,links=len(links),on_closed_path=int(closed.sum()),network_transitions_per_step=rate,
                entry_transitions_per_step=float(moved.mean()),time_near_a_pattern=near,mean_gain=float(net.gain.mean()))


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {}
    for k,v in cells.items():
        count = v[0]["nodes"]
        row = dict(networks=len(v),nodes=count,nodes_on_a_closed_path=float(np.mean([x["on_closed_path"] for x in v])))
        for b in ("near","between","far"):
            n = sum(x["bins"][b]["events"] for x in v)
            row[b] = dict(events=n,**{q:(sum(x["bins"][b][q] for x in v)/n/count if n else None) for q in ("decided","kept","differing_at_the_reset")})
        entry = float(np.mean([x["entry_transitions_per_step"] for x in v]))
        row.update(steps_with_one_pattern=1/max(entry,1e-9),**{q:float(np.mean([x[q] for x in v])) for q in ("network_transitions_per_step","time_near_a_pattern")})
        table[k] = row
    f = FORECAST
    ok = lambda k,b="near":k in table and table[k][b]["events"]>=20
    near = {k:v["near"]["decided"] for k,v in table.items() if ok(k)}
    ratio = {k:v["near"]["decided"]/max(v["far"]["decided"],1e-9) for k,v in table.items() if ok(k) and ok(k,"far")}
    keep = {k:v["near"]["kept"]/v["near"]["decided"] for k,v in table.items() if ok(k) and v["near"]["decided"]>0}
    pairs = lambda a,b:{k:near[k]/max(near[k.replace(a,b)],1e-9) for k in near if f":{a}:" in k and k.replace(a,b) in near}
    eq,sh = pairs("equal","published"),pairs("real","shuffled")
    pub = {k:v for k,v in ratio.items() if ":real:published:" in k}
    checks = dict(share_decided_near_a_transition=near,near_over_far=ratio,kept_share_after_the_reset=keep,equal_over_published=eq,real_over_shuffled=sh)
    checks["forecast_met"] = dict(
        near_a_transition=bool(pub) and all(v>=f["near_over_far"] for v in pub.values()),
        large_share=all(v>=f["share"] for k,v in near.items() if ":real:published:" in k and k.split(":")[0] in ("fly_larva","macaque71")),
        equal_decides_more=bool(eq) and all(v>=f["equal_over_published"] for v in eq.values()),
        wiring_indifferent=bool(sh) and all(1/f["shuffled"]<v<f["shuffled"] for v in sh.values()),
        kept=bool(keep) and all(v>=f["kept"] for v in keep.values()))
    return dict(sources=SOURCES,inputs=ids,key="diagram : wiring : shares of the incoming strength : strength of the fatigue",table=table,
                checks=checks,forecast=FORECAST,
                scope="Every node one self-tuned module of 128 units and eight patterns, noise 1, incoming strength 0.6 per node, gains "
                      "tuned at each fatigue and multiplied by 4. Decided, kept and differing are shares of all nodes 512 steps after an "
                      "8-step event at the entry node; kept is read in a copy whose entry node was set back to the undisturbed copy 64 "
                      "steps after the event began. Four networks per cell, 24 entries each (8 for the larval fly) and six events. Cells "
                      "with fewer than 20 events in a bin are left out of the checks.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
