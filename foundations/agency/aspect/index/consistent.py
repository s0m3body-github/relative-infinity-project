"""Is a silenced side restored when the content the pair holds is also what each ring asks for?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import engine

HERE = Path(__file__).parent
NAME = "agency-index-consistent-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("consistent.py","engine.py")}
RING,UNITS,STORED,LINK,BURN,TRIALS,SILENT,AFTER = 8,256,8,.3,1024,48,64,256
KINDS = ("aligned","mirror","different")
CROSSES = (.1,.3,1.)
MARGINS = (2.,4.,8.)
# mirror.py: pairs of counterparts alone restore a silenced side (0.88 to 0.94) and rings added inside each side take the
# free side away, whatever their links (0.12 to 0.59 kept). Proposed reason: with links of 1 between counterparts and 0.3
# round the ring, every pair settles on a pattern of its own, and the ring links then ask each module for a pattern it does
# not hold. A ring link is satisfied when its target holds the pattern, with the sign, that the link maps the held pattern
# of its source to. Here the link between counterparts is 0.1, 0.3 or 1, weaker than, equal to or stronger than the ring.
# Written before the run. (1) Over all cells the share of the free side kept through the silence rises with the share of
# ring links satisfied before it: rank correlation at least 0.7. (2) Aligned rings with counterpart links of 0.1 have at
# least 0.9 of ring links satisfied. (3) Every cell with at least 0.9 satisfied keeps at least 0.9 of the free side,
# restores at least 0.8 of the silenced side and keeps at most 0.25 after both are silenced. If (1) fails the proposed
# reason is wrong.
FORECAST = dict(rank=.7,satisfied=.9,held=.9,restored=.8,both_sides=.25)


def run(part):
    kind,cross_strength,margin,seed = part.split(":")
    engine.FATIGUE = 0.
    ring = [(a,(a-1)%RING,LINK) for a in range(RING)]+[(RING+a,RING+(a-1)%RING,LINK) for a in range(RING)]
    pairs = [(a,RING+a,1.) for a in range(RING)]+[(RING+a,a,1.) for a in range(RING)]
    rng = np.random.default_rng([20274900+int(seed)])
    noise = np.random.default_rng([20275000+int(seed),KINDS.index(kind),int(100*float(cross_strength))])
    scramble = np.random.default_rng([20275100+int(seed)])
    net = engine.Net(2*RING,ring+pairs,rng,UNITS,STORED)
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
    net.strength[cross] = float(cross_strength)
    net.gain = (net.gain*float(margin)).astype(np.float32)
    A,B,every = slice(0,RING),slice(RING,2*RING),slice(0,2*RING)
    x,a = net.start(noise,TRIALS)
    for t in range(BURN):
        x,a = net.step(x,a,net.draw(noise,TRIALS))
    def satisfied(x):
        o = net.overlaps(x)
        i = np.abs(o).argmax(axis=2)
        s = np.sign(np.take_along_axis(o,i[...,None],axis=2)[...,0])
        near = np.abs(o).max(axis=2)>engine.NEAR
        hit = count = 0
        for j in np.flatnonzero(~cross):
            t,u = int(net.target[j]),int(net.source[j])
            both = near[:,t]&near[:,u]
            hit += int((both&(net.order[j][i[:,t]]==i[:,u])&(s[:,t]==s[:,u])).sum())
            count += int(both.sum())
        return hit/max(count,1)
    before = satisfied(x)
    names = ("never","one","both")
    c = {k:[x.copy(),a.copy()] for k in names}
    share = lambda hit,near:float(hit.sum()/max(near.sum(),1))
    free = None
    for t in range(SILENT+AFTER):
        z = net.draw(noise,TRIALS)
        fresh = scramble.choice((-1.,1.),size=x.shape).astype(np.float32)
        for k in names:
            c[k][0],c[k][1] = net.step(c[k][0],c[k][1],z)
            if t<SILENT and k!="never":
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
    i0,n0 = net.held(x)
    return dict(ring_links_satisfied=before,ring_links_satisfied_after_one=satisfied(c["one"][0]),free_side_at_last_silent_step=free,
                silenced_side_restored=agree("one",A),after_silencing_both=agree("both",every),
                counterparts_same=share(na[:,A]&na[:,B]&(ia[:,A]==ia[:,B]),na[:,A]&na[:,B]),
                undisturbed_still_the_same_pattern=share(na&n0&(ia==i0),n0),mean_gain=float(net.gain.mean()))


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.rsplit(":",1)[0],[]).append(r["row"])
    table = {k:dict(networks=len(v),**{q:float(np.mean([x[q] for x in v])) for q in v[0]}) for k,v in cells.items()}
    f = FORECAST
    rank = lambda v:np.argsort(np.argsort(v)).astype(float)
    keys = sorted(table)
    rho = float(np.corrcoef(rank([table[k]["ring_links_satisfied"] for k in keys]),rank([table[k]["free_side_at_last_silent_step"] for k in keys]))[0,1])
    good = [k for k in keys if table[k]["ring_links_satisfied"]>=f["satisfied"]]
    ok = {k:table[k]["free_side_at_last_silent_step"]>=f["held"] and table[k]["silenced_side_restored"]>=f["restored"]
            and table[k]["after_silencing_both"]<=f["both_sides"] for k in good}
    checks = dict(rank_correlation_of_satisfied_and_kept=rho,cells_with_the_ring_satisfied=ok)
    checks["forecast_met"] = dict(rises=rho>=f["rank"],aligned_weak_satisfied=all(table[f"aligned:0.1:{m}"]["ring_links_satisfied"]>=f["satisfied"] for m in MARGINS),
                                  satisfied_cells_restore=bool(ok) and all(ok.values()))
    return dict(sources=SOURCES,inputs=ids,key="ring links of the two sides : link between counterparts : margin on every tuned gain",
                table=table,checks=checks,forecast=FORECAST,
                scope="Two rings of eight self-tuned modules of 256 units and eight patterns, noise 1, no fatigue, ring links 0.3, "
                      "counterparts linked like with like, gains tuned with the counterparts apart. Silenced units get a fresh random "
                      "state at every one of 64 steps. Agreement is with the copy under the same noise that was never silenced, 256 "
                      "steps after the silence. Four networks of 48 trials per cell.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
