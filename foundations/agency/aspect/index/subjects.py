"""What has to be reset together to erase a chance event: do copies of the report count, and when do two loops become one?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index.engine import Net

HERE = Path(__file__).parent
NAME = "agency-index-subjects-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {f:sha(HERE/f) for f in ("subjects.py","engine.py")}
RING,UNITS,STORED,LINK,BURN,EVENT,ERASE,TRIALS = 8,256,8,.3,1024,64,512,48
AFTER = (16,64,256,1024,3584)
COPIES = (0,8,32)
CROSS = (0.,.03,.1,.3,1.)
CASES = [f"copies_{r}" for r in COPIES]+[f"two_{c}" for c in CROSS]
RESETS = ("none","entry","loop","rest")
# copies_r: a ring of eight modules and r further modules, each driven by one ring module and driving nothing. They stand for
# duplicated readouts of the loop. two_c: two rings of eight; the last module of each also drives the first module of the
# other with strength c. The event is 64 steps of unrelated noise in module 0. 512 steps after the start one set of modules
# is reset to the undisturbed copy: nothing, the entry module, the whole first ring (loop), or every other module (rest).
# All four resets share the network, the start and the noise.
# Written before the run, at the last step. (0) Checks of the code: with c = 0 the second ring differs in no unit and a reset
# of the first ring leaves nothing anywhere; resetting the copies leaves the ring exactly as without a reset. (1) After the
# ring is reset its copies hold less than a tenth of what they hold without a reset. (2) After the copies are reset they hold
# at least 0.8 of what they hold without a reset. (3) The ring holds the same with 0, 8 and 32 copies, within a quarter.
# (4) Two rings: the share of the first ring's held modules that returns after the whole ring is reset is at most 0.2 at
# c = 0.03 and at least 0.5 at c = 0.3, and does not fall by more than 0.1 from one strength to the next.
FORECAST = dict(copies_after_loop_reset=.1,copies_after_own_reset=.8,ring_within=.25,weak=.2,strong=.5,slack=.1)


def wiring(case):
    kind,value = case.split("_")
    ring = [(a,(a-1)%RING,LINK) for a in range(RING)]
    if kind=="copies":
        return RING+int(value),ring+[(RING+j,j%RING,LINK) for j in range(int(value))]
    other = [(RING+a,RING+(a-1)%RING,LINK) for a in range(RING)]
    cross = [(0,2*RING-1,float(value)),(RING,RING-1,float(value))] if float(value) else []
    return 2*RING,ring+other+cross


def run(part):
    case,seed = part.split(":")
    count,edges = wiring(case)
    rng = np.random.default_rng([20271900+int(seed),CASES.index(case)])
    noise = np.random.default_rng([20272000+int(seed),CASES.index(case)])
    net = Net(count,edges,rng,UNITS,STORED)
    net.tune(noise,24)
    xa,aa = net.start(noise,TRIALS)
    for t in range(BURN):
        xa,aa = net.step(xa,aa,net.draw(noise,TRIALS))
    sets = dict(none=[],entry=[0],loop=list(range(RING)),rest=list(range(RING,count)))
    x,a = xa.copy(),aa.copy()
    out = {}
    for t in range(ERASE):
        za = net.draw(noise,TRIALS)
        zb = za
        if t<EVENT:
            zb = za.copy()
            zb[:,0] = noise.standard_normal((TRIALS,UNITS),dtype=np.float32)
        xa,aa = net.step(xa,aa,za)
        x,a = net.step(x,a,zb)
    d = net.differ(xa,x)
    out["before"] = dict(loop=float(d[:,:RING].sum(axis=1).mean()),rest=float(d[:,RING:].sum(axis=1).mean()))
    copies = {}
    for k,s in sets.items():
        xk,ak = x.copy(),a.copy()
        xk[:,s],ak[:,s] = xa[:,s],aa[:,s]
        copies[k] = [xk,ak]
        out[k] = dict(loop=[],rest=[],entry_units=[],loop_units=[],rest_units=[])
    for t in range(1,AFTER[-1]+1):
        za = net.draw(noise,TRIALS)
        xa,aa = net.step(xa,aa,za)
        for k,c in copies.items():
            c[0],c[1] = net.step(c[0],c[1],za)
            if t in AFTER:
                d,u = net.differ(xa,c[0]),xa!=c[0]
                out[k]["loop"].append(float(d[:,:RING].sum(axis=1).mean()))
                out[k]["rest"].append(float(d[:,RING:].sum(axis=1).mean()))
                out[k]["entry_units"].append(float(u[:,0].mean()))
                out[k]["loop_units"].append(float(u[:,:RING].mean()))
                out[k]["rest_units"].append(float(u[:,RING:].mean()) if count>RING else 0.)
    d0,d1 = net.differ(xa,copies["none"][0]),net.differ(xa,copies["rest"][0])
    out["loop_same_without_and_with_rest_reset"] = bool((copies["none"][0][:,:RING]==copies["rest"][0][:,:RING]).all()) if case.startswith("copies") else None
    out["trials_loop_and_rest_both_held"] = float((d0[:,:RING].any(axis=1)&d0[:,RING:].any(axis=1)).mean()) if count>RING else 0.
    out["trials_loop_held"] = float(d0[:,:RING].any(axis=1).mean())
    return out


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    cells = {}
    for (p,),r in sorted(data.items()):
        cells.setdefault(p.split(":")[0],[]).append(r["row"])
    last = lambda v,k,q:float(np.mean([x[k][q][-1] for x in v]))
    table = {c:dict(networks=len(v),before=dict(loop=float(np.mean([x["before"]["loop"] for x in v])),rest=float(np.mean([x["before"]["rest"] for x in v]))),
                    **{k:dict(loop=last(v,k,"loop"),rest=last(v,k,"rest"),entry_units=last(v,k,"entry_units"),loop_units=last(v,k,"loop_units"),
                              rest_units=last(v,k,"rest_units"),
                              course=dict(steps_after_reset=list(AFTER),loop=np.mean([x[k]["loop"] for x in v],axis=0).tolist(),
                                          rest=np.mean([x[k]["rest"] for x in v],axis=0).tolist())) for k in RESETS},
                    trials_loop_held=float(np.mean([x["trials_loop_held"] for x in v])),
                    trials_loop_and_rest_both_held=float(np.mean([x["trials_loop_and_rest_both_held"] for x in v])),
                    loop_same_without_and_with_rest_reset=all(x["loop_same_without_and_with_rest_reset"] is not False for x in v))
             for c,v in cells.items()}
    f = FORECAST
    share = lambda c,k,g:table[c][k][g]/max(table[c]["none"][g],1e-9)
    unity = {str(c):share(f"two_{c}","loop","loop") for c in CROSS}
    ring = {str(r):table[f"copies_{r}"]["none"]["loop"] for r in COPIES}
    checks = dict(second_ring_units_uncoupled=max(table["two_0.0"][k]["rest_units"] for k in RESETS),
                  left_after_loop_reset_uncoupled=table["two_0.0"]["loop"]["loop_units"],
                  ring_exactly_unchanged_by_resetting_copies=all(table[f"copies_{r}"]["loop_same_without_and_with_rest_reset"] for r in COPIES),
                  copies_after_loop_reset={str(r):share(f"copies_{r}","loop","rest") for r in COPIES[1:]},
                  copies_after_own_reset={str(r):share(f"copies_{r}","rest","rest") for r in COPIES[1:]},
                  ring_held_by_copies=ring,return_of_first_ring_after_its_reset=unity,
                  second_ring_over_first_without_reset={str(c):table[f"two_{c}"]["none"]["rest"]/max(table[f"two_{c}"]["none"]["loop"],1e-9) for c in CROSS})
    u = [unity[str(c)] for c in CROSS]
    checks["forecast_met"] = dict(
        zero=checks["second_ring_units_uncoupled"]==0 and checks["left_after_loop_reset_uncoupled"]==0 and checks["ring_exactly_unchanged_by_resetting_copies"],
        copies_lose=all(v<f["copies_after_loop_reset"] for v in checks["copies_after_loop_reset"].values()),
        copies_regain=all(v>=f["copies_after_own_reset"] for v in checks["copies_after_own_reset"].values()),
        ring_unchanged=all(abs(ring[str(r)]/max(ring["0"],1e-9)-1)<=f["ring_within"] for r in COPIES[1:]),
        two_rings=unity["0.03"]<=f["weak"] and unity["0.3"]>=f["strong"] and all(b>=a-f["slack"] for a,b in zip(u,u[1:])))
    return dict(sources=SOURCES,inputs=ids,key="case, then the set of modules reset 512 steps after the event began",table=table,
                checks=checks,forecast=FORECAST,
                scope="Self-tuned modules of 256 units and eight patterns, noise 1, ring links of strength 0.3. loop: the ring of eight "
                      "that receives the event. rest: the copies driven by that ring, or the second ring. Values are modules holding "
                      "a different pattern 3,584 steps after the reset unless a course is given. Four networks of 48 trials per case.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
