"""Does chance decide content only near the moments at which a held pattern gives way?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine

HERE = Path(__file__).parent
NAME = "agency-index-dwell-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("dwell.py","engine.py")}
RING,UNITS,STORED,LINK,BURN,TRIALS,EVENT,READ = 8,256,8,.3,1024,48,8,256
EVENTS = tuple(64+48*j for j in range(12))
SPAN = EVENTS[-1]+READ+1
BINS = ((0,8),(8,16),(16,32),(32,64),(64,128),(128,10**9))
# moment.py: in a network with a gain margin a chance event decides content only in the first steps of settling. A network
# that holds firmly and still changes its content now and then would therefore decide by chance at its own transitions and
# nowhere else. Here one ring of eight modules has a gain margin and a fatigue of varied strength, so that a held pattern is
# firm for a while and then gives way. A transition of a module is a step at which it is near a pattern and that pattern, or
# its sign, is not the one it last held. Twelve events, 8 steps of unrelated noise in module 0, arrive at fixed times; each
# is classed by the number of steps from its start to the next transition of module 0 in the copy without the event.
# Decided: modules holding a different pattern 256 steps after the event began.
# Written before the run. (1) At least one cell holds firmly and still moves: module 0 stays with a pattern for 32 steps or
# more on average and has at least one transition in 256 steps. (2) In every such cell an event that begins fewer than 8
# steps before a transition decides at least five times as much as one that begins 32 to 64 steps before one. (3) In those
# cells an event 64 steps or more before the next transition decides fewer than 0.1 modules.
# First run (dwell_first_results.json), margins 1 to 4 and fatigues 1 to 16: no cell met (1); the cells were either restless
# (a pattern for 4 to 24 steps) or frozen, and the nearest held a pattern for 30.8 steps. Its readings agree with (2) and (3)
# all the same: at margin 4 and fatigue 8 an event decided 1.29, 0.56 and 0.07 modules when the next transition was 0 to 8,
# 8 to 16 and 16 to 32 steps away, and none in 82 events further away. This run uses the same forecasts on a grid placed
# between the frozen and the restless cells, with six networks per cell.
FORECAST = dict(dwell=32.,rate=1/256,ratio=5.,quiet=.1)


def run(part):
    margin,fatigue,seed = part.split(":")
    engine.FATIGUE = float(fatigue)
    rng = np.random.default_rng([20274200+int(seed)])
    noise = np.random.default_rng([20274300+int(seed),int(100*float(margin)),int(100*float(fatigue))])
    net = engine.Net(RING,[(a,(a-1)%RING,LINK) for a in range(RING)],rng,UNITS,STORED)
    net.tune(noise,24)
    net.gain = (net.gain*float(margin)).astype(np.float32)
    x,a = net.start(noise,TRIALS)
    for t in range(BURN):
        x,a = net.step(x,a,net.draw(noise,TRIALS))
    def state(x):
        o = net.overlaps(x)[:,0]
        i = np.abs(o).argmax(axis=1)
        s = np.sign(np.take_along_axis(o,i[:,None],axis=1)[:,0])
        return i,s,np.abs(o).max(axis=1)>engine.NEAR
    li,ls,_ = state(x)
    moved,index_moved,near = np.zeros((SPAN,TRIALS),bool),np.zeros((SPAN,TRIALS),bool),0.
    live,decided,flips = {},np.zeros((len(EVENTS),TRIALS)),0.
    for t in range(SPAN):
        z = net.draw(noise,TRIALS)
        other = noise.standard_normal((TRIALS,UNITS),dtype=np.float32)
        if t in EVENTS:
            live[t] = [x.copy(),a.copy()]
        y,a = net.step(x,a,z)
        flips += float((y!=x).mean())/SPAN
        x = y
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
        moved[t] = n&((i!=li)|(s!=ls))
        index_moved[t] = n&(i!=li)
        li,ls = np.where(n,i,li),np.where(n,s,ls)
        near += float(n.mean())/SPAN
    bins = [dict(events=0,decided=0.,with_a_decision=0) for b in BINS]
    for j,t0 in enumerate(EVENTS):
        for r in range(TRIALS):
            nxt = np.flatnonzero(moved[t0:,r])
            wait = int(nxt[0]) if len(nxt) else 10**8
            k = [lo<=wait<hi for lo,hi in BINS].index(True)
            bins[k]["events"] += 1
            bins[k]["decided"] += float(decided[j,r])
            bins[k]["with_a_decision"] += int(decided[j,r]>0)
    rate = float(moved.mean())
    return dict(bins=bins,transitions_per_step=rate,steps_with_one_pattern=1/max(rate,1e-9),index_changes_per_step=float(index_moved.mean()),
                time_near_a_pattern=near,flip_rate=flips,decided_per_event=float(decided.mean()),mean_gain=float(net.gain.mean()))


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {}
    for k,v in cells.items():
        bins = []
        for b,(lo,hi) in enumerate(BINS):
            n = sum(x["bins"][b]["events"] for x in v)
            bins.append(dict(steps_to_next_transition=f"{lo} to {hi}" if hi<10**9 else f"{lo} or more",events=n,
                             decided=sum(x["bins"][b]["decided"] for x in v)/n if n else None,
                             with_a_decision=sum(x["bins"][b]["with_a_decision"] for x in v)/n if n else None))
        rate = float(np.mean([x["transitions_per_step"] for x in v]))
        table[k] = dict(networks=len(v),bins=bins,transitions_per_step=rate,steps_with_one_pattern=1/max(rate,1e-9),
                        **{q:float(np.mean([x[q] for x in v])) for q in ("index_changes_per_step","time_near_a_pattern","flip_rate","decided_per_event","mean_gain")})
    f = FORECAST
    firm = [k for k,v in table.items() if v["steps_with_one_pattern"]>=f["dwell"] and v["transitions_per_step"]>=f["rate"]]
    ratio = {}
    for k in firm:
        b = table[k]["bins"]
        if b[0]["events"]>=20 and b[3]["events"]>=20:
            ratio[k] = b[0]["decided"]/max(b[3]["decided"],1e-9)
    far = lambda k:(sum(b["events"] for b in table[k]["bins"][4:]),sum((b["decided"] or 0.)*b["events"] for b in table[k]["bins"][4:]))
    quiet = {k:far(k)[1]/far(k)[0] for k in firm if far(k)[0]>=20}
    checks = dict(cells_that_hold_and_move=firm,decided_near_over_far=ratio,decided_far_from_a_transition=quiet,
                  index_of_cell={k:v["transitions_per_step"]*(v["bins"][0]["decided"] or 0.) for k,v in table.items()})
    checks["forecast_met"] = dict(exists=bool(firm),near=bool(ratio) and all(r>=f["ratio"] for r in ratio.values()),
                                  quiet=bool(quiet) and all(q<f["quiet"] for q in quiet.values()))
    return dict(sources=SOURCES,inputs=ids,key="margin on every tuned gain : strength of the fatigue",table=table,checks=checks,forecast=FORECAST,
                scope="One ring of eight self-tuned modules of 256 units and eight patterns, noise 1, ring links 0.3, gains tuned at each "
                      "fatigue and then multiplied by the margin. Six networks of 48 trials and twelve events per cell. Bins with "
                      "fewer than 20 events are not used in the checks.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
