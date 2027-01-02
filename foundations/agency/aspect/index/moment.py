"""Can chance decide content at the moment a network settles, and that content then be held and restored?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine

HERE = Path(__file__).parent
NAME = "agency-index-moment-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("moment.py","engine.py")}
RING,UNITS,STORED,LINK,CROSS,BURN,TRIALS,SILENT,EVENT = 8,256,8,.3,1.,1024,48,64,8
SETTLE,AFTER,LAG = 1024,1024,256
TIMES = (0,8,32,128,512)
MARGINS = (1.,2.,4.,6.)
FATIGUES = (0.,1.)
# margin.py: where a silenced side is restored, a chance event in the settled network decides nothing; where it decides
# content, nothing is restored. Both tests met the network in a settled state. Here every unit of both sides is first held
# off for 64 steps (clamped, which a push did not achieve at large gains) and then released, so the network has to fall into
# a pattern. A chance event, 8 steps of unrelated noise in module 0, arrives 0 to 512 steps after the release.
# Decided: modules holding a different pattern from the copy without the event, 1,024 steps after the release. Kept: the same
# 1,024 steps after module 0 was then reset to the copy without the event. Restored: the network that carries the content
# decided at the release has one side, or both, held off for 64 steps; agreement of the first side with its own undisturbed
# continuation 256 steps later.
# Written before the run. (1) At a margin of 4 an event at the release decides at least 2 of the 16 modules, and an event
# 512 steps later decides fewer than 0.2. (2) At least 0.8 of what the event at the release decided is kept after the reset.
# (3) That content is restored to at least 0.8 after one side is held off and to at most 0.3 after both. (4) At margin 1 and
# fatigue 1 an event decides at least 2 modules at every time, and at most 0.3 is restored after one side is held off.
# If (1) to (3) hold, one network decides by chance and holds against a large disturbance, at different moments.
# First run (moment_first_results.json), with the units held in the off state: at margins of 2 to 6 an event at the release
# decided 0.6 to 2.0 modules and one 8 steps later 0.01 to 0.14, so the window exists and (1) failed only on its size. But
# holding both sides off brought the old pattern back in 0.48 to 0.76 of cases, more often than holding one side off (0.11
# to 0.64). The off state overlaps some patterns more than others and the network falls back into those, so it was no
# neutral silence. In this run the held units are instead given a fresh random state at every step and their fatigue is
# cleared. Written before this run: (5) at margins 4 and 6 without fatigue one side is restored to at least 0.8 and both
# sides to at most 0.25; (6) at margins 2 to 6 an event at the release decides at least 1 module and an event 32 steps later
# fewer than 0.05.
FORECAST = dict(decided=2.,late=.2,kept_share=.8,restored=.8,both_sides=.3)


SCRAMBLE = np.random.default_rng(20273500)


def hold_off(x,a,old,sides):
    x[:,sides] = SCRAMBLE.choice((-1.,1.),size=x[:,sides].shape).astype(np.float32)
    a[:,sides] = 0.
    return x,a


def run(part):
    margin,fatigue,seed = part.split(":")
    engine.FATIGUE = float(fatigue)
    edges = [(a,(a-1)%RING,LINK) for a in range(RING)]+[(RING+a,RING+(a-1)%RING,LINK) for a in range(RING)]
    edges += [(a,RING+a,CROSS) for a in range(RING)]+[(RING+a,a,CROSS) for a in range(RING)]
    rng = np.random.default_rng([20273000+int(seed),FATIGUES.index(float(fatigue))])        # the same networks at every margin
    noise = np.random.default_rng([20273100+int(seed),FATIGUES.index(float(fatigue))])
    net = engine.Net(2*RING,edges,rng,UNITS,STORED)
    net.order[np.abs(net.target-net.source)==RING] = np.arange(STORED)
    net.tune(noise,24)
    net.gain = (net.gain*float(margin)).astype(np.float32)
    A,every = list(range(RING)),list(range(2*RING))
    x,a = net.start(noise,TRIALS)
    for t in range(BURN):
        x,a = net.step(x,a,net.draw(noise,TRIALS))
    for t in range(SILENT):
        y,b = net.step(x,a,net.draw(noise,TRIALS))
        x,a = hold_off(y,b,a,every)
    silent_overlap = float(np.abs(net.overlaps(x)).mean())
    copies = {k:[x.copy(),a.copy()] for k in ("base",)+TIMES}
    settled = []
    for t in range(SETTLE):
        z = net.draw(noise,TRIALS)
        other = noise.standard_normal((TRIALS,UNITS),dtype=np.float32)
        for k,c in copies.items():
            zk = z
            if k!="base" and k<=t<k+EVENT:
                zk = z.copy()
                zk[:,0] = other
            c[0],c[1] = net.step(c[0],c[1],zk)
        if t in (16,64,256,SETTLE-1):
            settled.append(float(net.held(copies["base"][0])[1].mean()))
    base = copies["base"]
    decided = {k:net.differ(base[0],copies[k][0]) for k in TIMES}
    out = dict(silent_overlap=silent_overlap,near_a_pattern_after_release=settled,
               decided={str(k):float(d.sum(axis=1).mean()) for k,d in decided.items()},
               decided_first_ring={str(k):float(d[:,:RING].sum(axis=1).mean()) for k,d in decided.items()},
               trials_with_a_decision={str(k):float(d.any(axis=1).mean()) for k,d in decided.items()})
    # Reset of the entry module, and the two silencings of the network that carries the content decided at the release
    first = copies[0]
    reset = {k:[copies[k][0].copy(),copies[k][1].copy()] for k in TIMES}
    for k,c in reset.items():
        c[0][:,0],c[1][:,0] = base[0][:,0],base[1][:,0]
    tests = {k:[first[0].copy(),first[1].copy()] for k in ("never","one","both")}
    i0,n0 = net.held(first[0])
    agreement = {}
    for t in range(AFTER):
        z = net.draw(noise,TRIALS)
        base[0],base[1] = net.step(base[0],base[1],z)
        for c in reset.values():
            c[0],c[1] = net.step(c[0],c[1],z)
        for k,c in tests.items():
            y,b = net.step(c[0],c[1],z)
            if t<SILENT and k!="never":
                y,b = hold_off(y,b,c[1],A if k=="one" else every)
            c[0],c[1] = y,b
        if t==SILENT+LAG-1:
            (ia,na),q = net.held(tests["never"][0]),{}
            for k in ("one","both"):
                ib,nb = net.held(tests[k][0])
                q[k] = float((na&nb&(ia==ib))[:,:RING].sum()/max(na[:,:RING].sum(),1))
            agreement = q
            still = float((na&n0&(ia==i0))[:,:RING].sum()/max(n0[:,:RING].sum(),1))
    kept = {k:net.differ(base[0],c[0]) for k,c in reset.items()}
    out.update(kept={str(k):float(d.sum(axis=1).mean()) for k,d in kept.items()},restored=agreement,
               undisturbed_still_the_same_pattern=still,flip_rate=float((net.step(base[0],base[1],net.draw(noise,TRIALS))[0]!=base[0]).mean()))
    return out


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    m = lambda v,q:float(np.mean([x[q] for x in v]))
    table = {k:dict(networks=len(v),event_steps_after_release=list(TIMES),
                    decided=[float(np.mean([x["decided"][str(t)] for x in v])) for t in TIMES],
                    trials_with_a_decision=[float(np.mean([x["trials_with_a_decision"][str(t)] for x in v])) for t in TIMES],
                    kept_after_entry_reset=[float(np.mean([x["kept"][str(t)] for x in v])) for t in TIMES],
                    restored_after_one_side=float(np.mean([x["restored"]["one"] for x in v])),
                    restored_after_both_sides=float(np.mean([x["restored"]["both"] for x in v])),
                    undisturbed_still_the_same_pattern=m(v,"undisturbed_still_the_same_pattern"),
                    near_a_pattern_16_64_256_1024_steps_after_release=np.mean([x["near_a_pattern_after_release"] for x in v],axis=0).tolist(),
                    mean_overlap_while_held_off=float(np.mean([x["silent_overlap"] for x in v])),flip_rate=m(v,"flip_rate")) for k,v in cells.items()}
    f = FORECAST
    grid = [(str(a),str(b)) for a in MARGINS for b in FATIGUES]
    both = [f"{a}:{b}" for a,b in grid if table[f"{a}:{b}"]["decided"][0]>=f["decided"] and table[f"{a}:{b}"]["restored_after_one_side"]>=f["restored"]]
    four = [table[f"4.0:{b}"] for b in FATIGUES]
    old = table["1.0:1.0"]
    checks = dict(cells_that_decide_at_release_and_restore=both,
                  kept_share_at_release={k:v["kept_after_entry_reset"][0]/max(v["decided"][0],1e-9) for k,v in table.items()})
    checks["forecast_met"] = dict(
        decides_at_release_only=all(v["decided"][0]>=f["decided"] and v["decided"][-1]<f["late"] for v in four),
        kept=all(v["kept_after_entry_reset"][0]>=f["kept_share"]*v["decided"][0] for v in four),
        restored=all(v["restored_after_one_side"]>=f["restored"] and v["restored_after_both_sides"]<=f["both_sides"] for v in four),
        tuned_regime=min(old["decided"])>=f["decided"] and old["restored_after_one_side"]<=f["both_sides"],
        restored_from_a_neutral_silence=all(table[f"{a}:0.0"]["restored_after_one_side"]>=.8 and table[f"{a}:0.0"]["restored_after_both_sides"]<=.25 for a in ("4.0","6.0")),
        window=all(table[f"{a}:{b}"]["decided"][0]>=1 and table[f"{a}:{b}"]["decided"][2]<.05 for a in ("2.0","4.0","6.0") for b in FATIGUES))
    return dict(sources=SOURCES,inputs=ids,key="margin on every tuned gain : fatigue",table=table,checks=checks,forecast=FORECAST,
                scope="Two rings of eight self-tuned modules of 256 units and eight patterns, noise 1, ring links 0.3, counterparts linked "
                      "like with like at strength 1, gains tuned with both sides present and multiplied by the margin. Holding off "
                      "gives the units a fresh random state at every step. Four networks of 48 trials per cell, the same networks at "
                      "every margin.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
