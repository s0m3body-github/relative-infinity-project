"""Two sides with the same internal links: is a silenced side restored, and does chance decide at the release?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine

HERE = Path(__file__).parent
NAME = "agency-index-mirror-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("mirror.py","engine.py")}
RING,UNITS,STORED,LINK,CROSS,BURN,TRIALS,SILENT,EVENT,AFTER = 8,256,8,.3,1.,1024,48,64,8,256
KINDS = ("different","mirror","aligned","pairs")
MARGINS = (2.,4.,8.)
# trace.py: the free side gave way because of its own ring. Without the ring links it kept its pattern in 0.94 to 0.96 of
# cases while the counterpart was scrambled; with them it moved cleanly to another pattern even when the counterpart sent
# nothing. Each ring link maps pattern k to a pattern drawn at random for that link, and the two sides drew differently, so
# the two sides never held the same content for the same reason: the strong links between counterparts forced a common
# pattern on two rings that each wanted another. That was no redundant copy.
# different: as before. mirror: every ring link of the second side maps patterns as the matching link of the first.
# aligned: every ring link maps like to like. Gains tuned with the counterparts apart, no fatigue, neutral silence.
# Written before the run. (1) mirror and aligned, every margin: the free side keeps the pattern through the silence (at
# least 0.9), the silenced side is restored (at least 0.8 after 256 steps), and after silencing both at most 0.25 remains.
# (2) different: the free side keeps less than 0.6 at margins 2 and 4. (3) mirror and aligned: 8 steps of unrelated noise in
# one module at the release from a silence of both sides decide at least 0.5 modules, the same noise 32 steps later fewer
# than 0.1, and in the settled network fewer than 0.1. If (1) and (3) hold, one network restores a silenced side from the
# other and lets chance decide its content at the moment it settles.
# First run (three kinds; the same numbers are reproduced here): (1) failed. The free side kept 0.12 to 0.58 with mirrored
# or aligned ring links, so a ring alone does not hold what the pair held, whatever its links. One silenced side came back to
# 0.32 to 0.59 at margins 4 and 8, both to 0.12, and (3) held. Added kind 'pairs': no ring links at all, so the only loops are
# the pairs of counterparts. Written before this run: (4) pairs, every margin: the free side keeps at least 0.9, the silenced
# side is restored to at least 0.8, after silencing both at most 0.25 remains, and an event at the release decides at least
# 0.5 modules, 32 steps later and settled fewer than 0.1.
FORECAST = dict(held=.9,restored=.8,both_sides=.25,different=.6,release=.5,later=.1)


def run(part):
    kind,margin,seed = part.split(":")
    engine.FATIGUE = 0.
    ring = [(a,(a-1)%RING,LINK) for a in range(RING)]+[(RING+a,RING+(a-1)%RING,LINK) for a in range(RING)]
    pairs = [(a,RING+a,CROSS) for a in range(RING)]+[(RING+a,a,CROSS) for a in range(RING)]
    rng = np.random.default_rng([20274400+int(seed)])
    noise = np.random.default_rng([20274500+int(seed),KINDS.index(kind)])
    scramble = np.random.default_rng([20274600+int(seed)])
    net = engine.Net(2*RING,pairs+([] if kind=="pairs" else ring),rng,UNITS,STORED)
    cross = np.abs(net.target-net.source)==RING
    net.order[cross] = np.arange(STORED)
    where = {(int(t),int(s)):j for j,(t,s) in enumerate(zip(net.target,net.source))}
    for (t,s),j in where.items():
        if not cross[j]:
            if kind=="aligned":
                net.order[j] = np.arange(STORED)
            elif kind=="mirror" and t>=RING:
                net.order[j] = net.order[where[(t-RING,s-RING)]]
    net.strength[cross] = 0.
    net.tune(noise,24)
    net.strength[cross] = CROSS
    net.gain = (net.gain*float(margin)).astype(np.float32)
    A,B,every = slice(0,RING),slice(RING,2*RING),slice(0,2*RING)
    x,a = net.start(noise,TRIALS)
    for t in range(BURN):
        x,a = net.step(x,a,net.draw(noise,TRIALS))
    names = ("never","settled_event","one","both","both_event","both_late")
    c = {k:[x.copy(),a.copy()] for k in names}
    share = lambda hit,near:float(hit.sum()/max(near.sum(),1))
    free = None
    for t in range(SILENT+AFTER):
        z = net.draw(noise,TRIALS)
        other = noise.standard_normal((TRIALS,UNITS),dtype=np.float32)
        fresh = scramble.choice((-1.,1.),size=x.shape).astype(np.float32)
        for k in names:
            zk = z
            if (k=="settled_event" and t<EVENT) or (k=="both_event" and SILENT<=t<SILENT+EVENT) or (k=="both_late" and SILENT+32<=t<SILENT+32+EVENT):
                zk = z.copy()
                zk[:,0] = other
            c[k][0],c[k][1] = net.step(c[k][0],c[k][1],zk)
            if t<SILENT and k!="never" and k!="settled_event":
                sides = A if k=="one" else every
                c[k][0][:,sides] = fresh[:,sides]
                c[k][1][:,sides] = 0.
        if t==SILENT-1:
            (ia,na),(ib,nb) = net.held(c["never"][0]),net.held(c["one"][0])
            free = share((na&nb&(ia==ib))[:,B],na[:,B])
    ia,na = net.held(c["never"][0])
    def agree(k,sides):
        ib,nb = net.held(c[k][0])
        return share((na&nb&(ia==ib))[:,sides],na[:,sides])
    ib,nb = net.held(c["one"][0])
    decided = lambda p,q:float(net.differ(c[p][0],c[q][0]).sum(axis=1).mean())
    i0,n0 = net.held(x)
    return dict(free_side_at_last_silent_step=free,silenced_side_restored=agree("one",A),free_side_afterwards=agree("one",B),
                after_silencing_both=agree("both",every),sides_agree_after_one=share(nb[:,A]&nb[:,B]&(ib[:,A]==ib[:,B]),nb[:,B]),
                counterparts_same=share(na[:,A]&na[:,B]&(ia[:,A]==ia[:,B]),na[:,A]&na[:,B]),
                undisturbed_still_the_same_pattern=share(na&n0&(ia==i0),n0),
                decided_at_release=decided("both","both_event"),decided_32_steps_later=decided("both","both_late"),
                decided_when_settled=decided("never","settled_event"),mean_gain=float(net.gain.mean()))


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {k:dict(networks=len(v),**{q:float(np.mean([x[q] for x in v])) for q in v[0]}) for k,v in cells.items()}
    f = FORECAST
    same = [f"{k}:{m}" for k in ("mirror","aligned","pairs") for m in MARGINS]
    ok1 = {k:table[k]["free_side_at_last_silent_step"]>=f["held"] and table[k]["silenced_side_restored"]>=f["restored"]
             and table[k]["after_silencing_both"]<=f["both_sides"] for k in same}
    ok3 = {k:table[k]["decided_at_release"]>=f["release"] and table[k]["decided_32_steps_later"]<f["later"]
             and table[k]["decided_when_settled"]<f["later"] for k in same}
    checks = dict(restores=ok1,decides_at_release_only=ok3,cells_that_restore_and_decide=[k for k in same if ok1[k] and ok3[k]])
    only = lambda ok,kinds:all(v for k,v in ok.items() if k.split(":")[0] in kinds)
    checks["forecast_met"] = dict(restored=only(ok1,("mirror","aligned")),pairs_restore_and_decide=only(ok1,("pairs",)) and only(ok3,("pairs",)),different_gives_way=all(table[f"different:{m}"]["free_side_at_last_silent_step"]<f["different"] for m in (2.,4.)),
                                  decides_at_release_only=only(ok3,("mirror","aligned")))
    return dict(sources=SOURCES,inputs=ids,key="ring links of the two sides : margin on every tuned gain",table=table,checks=checks,forecast=FORECAST,
                scope="Two rings of eight self-tuned modules of 256 units and eight patterns, noise 1, no fatigue, ring links 0.3, "
                      "counterparts linked like with like at strength 1, gains tuned with the counterparts apart. Silenced units get a "
                      "fresh random state at every one of 64 steps, the same in every copy. Agreement is with the copy under the same "
                      "noise that was never silenced, 256 steps after the silence. Four networks of 48 trials per cell.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
