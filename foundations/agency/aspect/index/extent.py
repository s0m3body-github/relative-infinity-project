"""How far does a decision at a transition reach, and how long is the window before it? Network size and gain margin."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine

HERE = Path(__file__).parent
NAME = "agency-index-extent-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("extent.py","engine.py")}
UNITS,STORED,LINK,BURN,EVENT,READ = 256,8,.3,1024,8,256
EVENTS = tuple(64+48*j for j in range(12))
EDGES = (0,8,16,32,64,128,256,10**9)
SIZES = (8,16,32,64)
# dwell.py: in a ring of eight modules with a gain margin and fatigue, a chance event decides content only in a window before
# a transition of the entry module, 0.3 to 0.4 of 8 modules, and the window reached further back at the larger margin.
# Part one, extent: rings of 8 to 64 modules at margin 4 and fatigue 3.5, plain or with as many random extra links of the
# same strength as there are modules. Part two, window: the plain ring of 8 at margins 6, 12 and 16 over a range of fatigues.
# A transition of a module is a step at which it is near a pattern that is not the one, or not the sign, it last held.
# Decided: modules holding a different pattern 256 steps after the event began. Events are 8 steps of unrelated noise in
# module 0, classed by the steps from their start to the next transition of module 0 in the copy without the event.
# Written before the run. (1) What one event decides does not grow with the network: for events under 8 steps from a
# transition the value at 64 modules is within a factor 1.5 of the value at 8, in the plain ring and with extra links.
# (2) Transitions per step of the whole network grow in proportion to its size: 64 against 8 modules gives 6 to 10 times.
# (3) At every size an event 64 steps or more from a transition decides fewer than 0.1 modules. If (1) to (3) hold, the
# count over a network is the number of its transitions times a local amount, and it grows with size only through the number
# of places at which transitions occur. (4) Window: among cells that hold a pattern for 64 to 1,024 steps, the furthest bin in
# which an event still decides half of what it decides in the best bin lies further back at margins 12 and 16 than at 6.
FORECAST = dict(size=1.5,rate=(6.,10.),quiet=.1,dwell=(64.,1024.))


def wiring(kind,count,rng):
    links = [(a,(a-1)%count,LINK) for a in range(count)]
    if kind=="extra":
        have = {(t,s) for t,s,_ in links}
        while len(links)<2*count:
            t,s = (int(v) for v in rng.integers(0,count,2))
            if t!=s and (t,s) not in have:
                have.add((t,s))
                links.append((t,s,LINK))
    return links


def run(part):
    kind,count,margin,fatigue,seed = part.split(":")
    count = int(count)
    trials = 48 if count<=16 else 24
    span = EVENTS[-1]+READ+1
    engine.FATIGUE = float(fatigue)
    rng = np.random.default_rng([20274700+int(seed),count,int(kind=="extra")])
    noise = np.random.default_rng([20274800+int(seed),count,int(kind=="extra"),int(100*float(margin)),int(100*float(fatigue))])
    net = engine.Net(count,wiring(kind,count,rng),rng,UNITS,STORED)
    net.tune(noise,24)
    net.gain = (net.gain*float(margin)).astype(np.float32)
    x,a = net.start(noise,trials)
    for t in range(BURN):
        x,a = net.step(x,a,net.draw(noise,trials))
    def state(x):
        o = net.overlaps(x)
        i = np.abs(o).argmax(axis=2)
        s = np.sign(np.take_along_axis(o,i[...,None],axis=2)[...,0])
        return i,s,np.abs(o).max(axis=2)>engine.NEAR
    li,ls,_ = state(x)
    moved,rate = np.zeros((span,trials),bool),0.
    live,decided = {},np.zeros((len(EVENTS),trials))
    for t in range(span):
        z = net.draw(noise,trials)
        other = noise.standard_normal((trials,UNITS),dtype=np.float32)
        if t in EVENTS:
            live[t] = [x.copy(),a.copy()]
        x,a = net.step(x,a,z)
        for t0 in list(live):
            c = live[t0]
            zk = z
            if t<t0+EVENT:
                zk = z.copy()
                zk[:,0] = other
            c[0],c[1] = net.step(c[0],c[1],zk)
            if t==t0+READ:
                decided[EVENTS.index(t0)] = net.differ(x,c[0]).sum(axis=1)
                del live[t0]
        i,s,n = state(x)
        m = n&((i!=li)|(s!=ls))
        moved[t] = m[:,0]
        rate += float(m.sum(axis=1).mean())/span
        li,ls = np.where(n,i,li),np.where(n,s,ls)
    bins = [dict(events=0,decided=0.) for b in EDGES[:-1]]
    for j,t0 in enumerate(EVENTS):
        for r in range(trials):
            nxt = np.flatnonzero(moved[t0:,r])
            wait = int(nxt[0]) if len(nxt) else 10**8
            k = int(np.searchsorted(EDGES,wait,side="right"))-1
            bins[k]["events"] += 1
            bins[k]["decided"] += float(decided[j,r])
    entry = float(moved.mean())
    return dict(bins=bins,network_transitions_per_step=rate,entry_transitions_per_step=entry,decided_per_event=float(decided.mean()),
                largest_decision=float(decided.max()),mean_gain=float(net.gain.mean()))


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {}
    for k,v in cells.items():
        bins = []
        for b in range(len(EDGES)-1):
            n = sum(x["bins"][b]["events"] for x in v)
            bins.append(dict(steps_to_next_transition=f"{EDGES[b]} to {EDGES[b+1]}" if EDGES[b+1]<10**9 else f"{EDGES[b]} or more",
                             events=n,decided=sum(x["bins"][b]["decided"] for x in v)/n if n else None))
        entry = float(np.mean([x["entry_transitions_per_step"] for x in v]))
        table[k] = dict(networks=len(v),bins=bins,steps_with_one_pattern=1/max(entry,1e-9),
                        **{q:float(np.mean([x[q] for x in v])) for q in ("network_transitions_per_step","decided_per_event","mean_gain")},
                        largest_decision=max(x["largest_decision"] for x in v))
    f = FORECAST
    def far(k,first=4):
        n = sum(b["events"] for b in table[k]["bins"][first:])
        return sum((b["decided"] or 0.)*b["events"] for b in table[k]["bins"][first:])/n if n>=20 else None
    ext = {w:{n:table[k] for n in SIZES for k in table if k.startswith(f"{w}:{n}:")} for w in ("ring","extra")}
    near = {w:{n:c["bins"][0]["decided"] for n,c in d.items()} for w,d in ext.items()}
    rate = {w:{n:c["network_transitions_per_step"] for n,c in d.items()} for w,d in ext.items()}
    quiet = {k:far(k) for k in table if int(k.split(":")[1])>8 or k.split(":")[2]=="4.0"}
    window = {}
    for k,v in table.items():
        if k.startswith("ring:8:") and f["dwell"][0]<=v["steps_with_one_pattern"]<=f["dwell"][1]:
            good = [(i,b["decided"]) for i,b in enumerate(v["bins"]) if b["events"]>=20]
            if good:
                best = max(d for i,d in good)
                window.setdefault(k.split(":")[2],{})[k] = EDGES[max(i for i,d in good if d>=best/2)+1] if best>0 else 0
    reach = {m:float(np.mean(list(w.values()))) for m,w in window.items()}
    checks = dict(decided_near_a_transition=near,network_transitions_per_step=rate,decided_far_from_a_transition=quiet,
                  window_reaches_back_to_steps=window,mean_window_by_margin=reach)
    checks["forecast_met"] = dict(
        local=all(1/f["size"]<=near[w][64]/max(near[w][8],1e-9)<=f["size"] for w in near),
        rate_with_size=all(f["rate"][0]<=rate[w][64]/max(rate[w][8],1e-9)<=f["rate"][1] for w in rate),
        quiet=all(q is not None and q<f["quiet"] for k,q in quiet.items() if k.split(":")[2]=="4.0"),
        window_grows="6.0" in reach and all(m in reach and reach[m]>reach["6.0"] for m in ("12.0","16.0")))
    return dict(sources=SOURCES,inputs=ids,key="wiring : modules : margin on every tuned gain : strength of the fatigue",table=table,checks=checks,
                forecast=FORECAST,
                scope="Self-tuned modules of 256 units and eight patterns, noise 1, links 0.3, gains tuned at each fatigue and then multiplied "
                      "by the margin. Four networks per cell of 48 trials (24 from 32 modules) and twelve events each. Bins with fewer than "
                      "20 events are not used in the checks. The window is the upper edge of the furthest bin in which an event decides at "
                      "least half of the best bin.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
