"""One chance event near a transition decided most of a network with extra links. Is that kept after a reset, and when does it start?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine

HERE = Path(__file__).parent
NAME = "agency-index-cascade-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("cascade.py","engine.py")}
UNITS,STORED,LINK,MARGIN,BURN,TRIALS,EVENT,RESET,READ = 256,8,.3,4.,1024,24,8,64,512
EVENTS = tuple(64+96*j for j in range(6))
NEAR,FAR = 16,64
# extent.py: in a plain ring an event under 8 steps from a transition decided about 1 module at every size from 8 to 64. With
# as many extra links as modules it decided 3.0, 6.0, 23.4 and 47.8 of 8, 16, 32 and 64 modules: the forecast that the amount
# is local failed, and in the two larger networks one 8-step event in one module decided three quarters of the whole. Those
# networks were restless (a pattern for 19 to 41 steps), and 'decided' was read without a reset, so it may be no more than
# two restless copies drifting apart. Here the entry module of one further copy is set back to the copy without the event
# 64 steps after the event began, state and fatigue, and all are read 512 steps after the event.
# Part r:N:fatigue is a ring of N modules with r*N extra random links of the same strength, margin 4.
# Written before the run. (1) With r = 1 an event under 16 steps from a transition decides at least half of the network at
# 32, 64 and 128 modules. (2) At least 0.8 of that is kept after the reset. (3) At 32 modules the share decided is below 0.1
# with r = 0 and 0.25 and at least 0.5 with r = 1 and 2. (4) An event 64 steps or more from a transition decides less than a
# tenth of what one under 16 steps decides, wherever both have 20 events.
FORECAST = dict(share=.5,kept=.8,low=.1,far=.1)


def wiring(ratio,count,rng):
    links = [(a,(a-1)%count,LINK) for a in range(count)]
    have = {(t,s) for t,s,_ in links}
    while len(links)<count+int(round(ratio*count)):
        t,s = (int(v) for v in rng.integers(0,count,2))
        if t!=s and (t,s) not in have:
            have.add((t,s))
            links.append((t,s,LINK))
    return links


def run(part):
    ratio,count,fatigue,seed = part.split(":")
    count,span = int(count),EVENTS[-1]+READ+1
    engine.FATIGUE = float(fatigue)
    tag = [int(seed),count,int(100*float(ratio)),int(100*float(fatigue))]
    rng = np.random.default_rng([20275200]+tag[:3])
    noise = np.random.default_rng([20275300]+tag)
    net = engine.Net(count,wiring(float(ratio),count,rng),rng,UNITS,STORED)
    net.tune(noise,24)
    net.gain = (net.gain*MARGIN).astype(np.float32)
    x,a = net.start(noise,TRIALS)
    for t in range(BURN):
        x,a = net.step(x,a,net.draw(noise,TRIALS))
    def state(x):
        o = net.overlaps(x)
        i = np.abs(o).argmax(axis=2)
        s = np.sign(np.take_along_axis(o,i[...,None],axis=2)[...,0])
        return i,s,np.abs(o).max(axis=2)>engine.NEAR
    li,ls,_ = state(x)
    moved,rate = np.zeros((span,TRIALS),bool),0.
    live = {}
    decided,kept,spread = (np.zeros((len(EVENTS),TRIALS)) for k in range(3))
    for t in range(span):
        z = net.draw(noise,TRIALS)
        other = noise.standard_normal((TRIALS,UNITS),dtype=np.float32)
        if t in EVENTS:
            live[t] = [[x.copy(),a.copy()]]
        x,a = net.step(x,a,z)
        for t0 in list(live):
            for j,c in enumerate(live[t0]):
                zk = z
                if j==0 and t<t0+EVENT:
                    zk = z.copy()
                    zk[:,0] = other
                c[0],c[1] = net.step(c[0],c[1],zk)
            if t==t0+RESET:
                e = EVENTS.index(t0)
                spread[e] = net.differ(x,live[t0][0][0]).sum(axis=1)
                c = [live[t0][0][0].copy(),live[t0][0][1].copy()]
                c[0][:,0],c[1][:,0] = x[:,0],a[:,0]
                live[t0].append(c)
            if t==t0+READ:
                e = EVENTS.index(t0)
                decided[e] = net.differ(x,live[t0][0][0]).sum(axis=1)
                kept[e] = net.differ(x,live[t0][1][0]).sum(axis=1)
                del live[t0]
        i,s,n = state(x)
        m = n&((i!=li)|(s!=ls))
        moved[t] = m[:,0]
        rate += float(m.sum(axis=1).mean())/span
        li,ls = np.where(n,i,li),np.where(n,s,ls)
    bins = {k:dict(events=0,decided=0.,kept=0.,differing_at_the_reset=0.) for k in ("near","between","far")}
    for j,t0 in enumerate(EVENTS):
        for r in range(TRIALS):
            nxt = np.flatnonzero(moved[t0:,r])
            wait = int(nxt[0]) if len(nxt) else 10**8
            b = bins["near" if wait<NEAR else "far" if wait>=FAR else "between"]
            b["events"] += 1
            b["decided"] += float(decided[j,r])
            b["kept"] += float(kept[j,r])
            b["differing_at_the_reset"] += float(spread[j,r])
    return dict(bins=bins,network_transitions_per_step=rate,entry_transitions_per_step=float(moved.mean()),modules=count,
                random_pair=float(1-1/(2*STORED)),mean_gain=float(net.gain.mean()))


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {}
    for k,v in cells.items():
        count = v[0]["modules"]
        row = dict(networks=len(v),modules=count)
        for b in ("near","between","far"):
            n = sum(x["bins"][b]["events"] for x in v)
            row[b] = dict(events=n,**{q:(sum(x["bins"][b][q] for x in v)/n/count if n else None) for q in ("decided","kept","differing_at_the_reset")})
        entry = float(np.mean([x["entry_transitions_per_step"] for x in v]))
        row.update(steps_with_one_pattern=1/max(entry,1e-9),network_transitions_per_step=float(np.mean([x["network_transitions_per_step"] for x in v])))
        table[k] = row
    f = FORECAST
    near = {k:v["near"]["decided"] for k,v in table.items() if v["near"]["events"]>=20}
    keep = {k:v["near"]["kept"]/v["near"]["decided"] for k,v in table.items() if v["near"]["events"]>=20 and v["near"]["decided"]>0}
    far = {k:v["far"]["decided"]/v["near"]["decided"] for k,v in table.items() if min(v["near"]["events"],v["far"]["events"])>=20 and v["near"]["decided"]>0}
    pick = lambda d,r,n:[v for k,v in d.items() if k.split(":")[0]==r and k.split(":")[1]==n]
    big = [v for n in ("32","64","128") for v in pick(near,"1.0",n)]
    checks = dict(share_of_the_network_decided_near_a_transition=near,kept_share_after_the_reset=keep,far_over_near=far)
    checks["forecast_met"] = dict(
        whole_network=bool(big) and all(v>=f["share"] for v in big),
        kept=all(keep[k]>=f["kept"] for k in keep if k.split(":")[0]=="1.0" and k.split(":")[1] in ("32","64","128")),
        switches_on=all(v<f["low"] for r in ("0.0","0.25") for v in pick(near,r,"32")) and all(v>=f["share"] for r in ("1.0","2.0") for v in pick(near,r,"32")),
        far_decides_little=bool(far) and all(v<f["far"] for v in far.values()))
    return dict(sources=SOURCES,inputs=ids,key="extra links per module : modules : strength of the fatigue",table=table,checks=checks,forecast=FORECAST,
                scope="Rings of self-tuned modules of 256 units and eight patterns with extra random links, all links 0.3, noise 1, gains "
                      "tuned at each fatigue and multiplied by 4. Decided, kept and differing are shares of all modules: decided 512 steps "
                      "after an 8-step event in module 0, kept the same in a copy whose entry module was set back to the undisturbed copy, "
                      "state and fatigue, 64 steps after the event began. Two unrelated states differ in 0.94 of modules. Near: the next "
                      "transition of module 0 is under 16 steps away; far: 64 or more. Four networks of 24 trials and six events per cell.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
