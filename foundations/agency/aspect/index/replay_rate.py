"""Replay as a rate: how the divergence grows with the number of open bits, in which states, and across machines."""
import base64
import hashlib
import json
import os
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import replay,wake

HERE = Path(__file__).parent
NAME = "agency-index-replay-rate-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"replay_rate.py":sha(HERE/"replay_rate.py"),"replay.py":sha(HERE/"replay.py"),"wake.py":sha(HERE/"wake.py")}
TRIALS,BURN,SETTLE,WINDOW,LAGS = 64,256,256,1024,(128,511,1023)
COUNT,UNITS,n = wake.COUNT,wake.UNITS,wake.COUNT*wake.UNITS
STATES = {"awake":(1.,True,1.),"sedated":(.5,True,1.),"cut":(1.,False,1.),"quiet":(1.,True,0.)}   # coupling, links between modules, own noise
DOSES = (1024,256,64,16,4,1)   # one measured clock bit every so many steps
# Cases. dose_R: awake, seeded noise, the clock bit decides whether one noise sample anywhere is reversed, every R steps.
# STATE_flip_R: the clock bit decides whether one unit anywhere is reversed. STATE_first: one such unit, in module 0, at the first
# step only. STATE_other: unrelated seeds. seed_before: a kernel seed drawn before the common state, so it belongs to the state.
# reseed_256: each replay takes a new kernel seed every 256 steps. machine: seeded, stored for comparison across machines.
# Written before the run. (1) seed_before is exactly zero. (2) reseed_256 is exactly zero at lag 128 and near the ceiling later.
# (3) The dose readings rise with dose, and four bits give between 2 and 6 times one bit. (4) With links cut, bits anywhere still
# give more than 0.3 of the awake reading, although one bit in module 0 reaches less than 0.25 of what it reaches awake: a
# saturated replay reading does not see disconnection, the reach of one bit does. (5) Sedated: one bit reaches less than 0.25 of
# awake. No forecast for the quiet network or for the comparison across machines.
FORECAST = dict(four_bits=(2.,6.),cut_anywhere_min=.3,reach_max=.25)


def prepared(seed):
    rng,noise = np.random.default_rng([20270900+seed,0]),np.random.default_rng([20270900+seed,1])
    xi,inside,between,unit = wake.build(rng)
    W,gain = inside+between,np.ones(n,np.float32)
    x,a = noise.choice((-1.,1.),size=(wake.TUNERS,n)).astype(np.float32),np.zeros((wake.TUNERS,n),np.float32)
    for t in range(wake.TUNE):
        h = gain*(x@W.T)-wake.FATIGUE*a+wake.LEVEL*noise.standard_normal((wake.TUNERS,n),dtype=np.float32)+1e-9
        y = np.where(h>=0,1.,-1.).astype(np.float32)
        gain = np.clip(gain*np.exp(wake.RATE*np.sign((y!=x).mean(axis=0)-wake.TARGET)),.01,100.).astype(np.float32)
        x,a = y,a+(y-a)/wake.TAU
    def step(x,a,z,state):
        factor,links,level = STATES[state]
        h = factor*(gain*(x@(W if links else inside).T)-wake.FATIGUE*a)+wake.LEVEL*level*z+1e-9
        y = np.where(h>=0,1.,-1.).astype(np.float32)
        return y,a+(y-a)/wake.TAU
    def held(x):
        o = np.einsum("tmu,mpu->tmp",x.reshape(TRIALS,COUNT,UNITS),xi)/UNITS
        return np.abs(o).argmax(axis=2),np.abs(o).max(axis=2)>wake.NEAR
    x,a = noise.choice((-1.,1.),size=(TRIALS,n)).astype(np.float32),np.zeros((TRIALS,n),np.float32)
    for t in range(BURN):
        x,a = step(x,a,noise.standard_normal((TRIALS,n),dtype=np.float32),"awake")
    return x,a,step,held,noise


def replay_once(x,a,step,held,case,state,seed,which,stats,before):
    kind,_,arg = case.partition("_")[2].partition("_") if case.split("_")[0] in STATES else (case.split("_")[0],"",case.split("_")[-1])
    base = np.random.default_rng([20270900+seed,2])
    place = np.random.default_rng([20270900+seed,3])
    if kind=="other":
        base = np.random.default_rng([20270900+seed,4+which])
    if case=="seed_before":
        base = np.random.default_rng(before)
    every = int(arg) if kind in ("dose","flip") else 0
    out,near = {},0.
    for t in range(WINDOW):
        if case=="reseed_256" and t and t%256==0:
            base = np.random.default_rng(int.from_bytes(os.urandom(16),"little"))
        z = base.standard_normal((TRIALS,n),dtype=np.float32)
        if (every and t%every==0) or (kind=="first" and t==0):
            sites = place.integers(UNITS if kind=="first" else n,size=TRIALS)
            for r in range(TRIALS):
                if replay.clock_bit(stats):
                    if kind=="dose":
                        z[r,sites[r]] *= -1
                    else:
                        x[r,sites[r]] *= -1
        x,a = step(x,a,z,state)
        near += float(held(x)[1].mean())/WINDOW
        if t in LAGS:
            out[t] = (held(x),x.copy())
    return out,near


def run(part):
    seed,case = part.split(":")[:2]
    seed = int(seed)
    state = case.split("_")[0] if case.split("_")[0] in STATES else "awake"
    x,a,step,held,noise = prepared(seed)
    for t in range(SETTLE):   # the common state is reached in the state under test
        x,a = step(x,a,noise.standard_normal((TRIALS,n),dtype=np.float32),state)
    before = int.from_bytes(os.urandom(16),"little")
    stats = [0,0,0,0]
    (one,near),(two,_) = (replay_once(x.copy(),a.copy(),step,held,case,state,seed,w,stats,before) for w in (0,1))
    row = dict(time_near_a_pattern=near)
    for t in LAGS:
        (ia,na),xa = one[t]
        (ib,nb),xb = two[t]
        differ = na&nb&(ia!=ib)
        row[f"modules_decided_{t}"] = float(differ.sum(axis=1).mean())
        row[f"units_differing_{t}"] = float((xa!=xb).mean())
    row["replays_identical"] = bool(all((one[t][1]==two[t][1]).all() for t in LAGS))
    if stats[0]:
        row.update(clock_kept=stats[2]/stats[0],clock_kept_ones=stats[3]/max(stats[2],1),clock_bits=stats[2]/(2*TRIALS))
    final = one[LAGS[-1]]
    row["digest"] = hashlib.sha256(final[1].tobytes()).hexdigest()
    if case=="machine":
        row["state"] = base64.b64encode(np.packbits(final[1]>0).tobytes()).decode()
        row["held"] = np.where(final[0][1],final[0][0],-1).tolist()
        try:
            cpu = [l for l in open("/proc/cpuinfo") if l.startswith("model name")][:1]
        except OSError:
            cpu = ["unreadable"]
        row["processor"] = hashlib.sha256("".join(cpu).encode()).hexdigest()[:6]   # a label, not the model
    return row


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    cases = sorted({p.split(":")[1] for p in rows}-{"machine"})
    fields = ["time_near_a_pattern"]+[f"modules_decided_{t}" for t in LAGS]+[f"units_differing_{t}" for t in LAGS]
    table = {}
    for c in cases:
        mine = [r for p,r in rows.items() if p.split(":")[1]==c]
        table[c] = dict(networks=len(mine),**{f:float(np.mean([r[f] for r in mine])) for f in fields},
                        per_network=[r["modules_decided_1023"] for r in mine],every_replay_identical=all(r["replays_identical"] for r in mine),
                        **{k:float(np.mean([r[k] for r in mine])) for k in ("clock_kept","clock_kept_ones","clock_bits") if k in mine[0]})
    m = lambda c,t=1023:table[c][f"modules_decided_{t}"]
    ceiling = m("awake_other")
    one = m("dose_1024")   # one bit, which differs between the replays half of the time
    law = {f"dose_{r}":dict(bits=1024/r,measured=m(f"dose_{r}"),saturating_law=float(ceiling*(1-np.exp(-(1024/r)*one/ceiling)))) for r in DOSES}
    checks = dict(seed_before_zero=table["seed_before"]["every_replay_identical"],
                  reseed_zero_before_first=m("reseed_256",128)==0,reseed_later=m("reseed_256")/ceiling,
                  dose_rises=all(m(f"dose_{a}")<=m(f"dose_{b}")*1.15 for a,b in zip(DOSES,DOSES[1:])),
                  four_bits_over_one=m("dose_256")/max(one,1e-6),
                  cut_anywhere_over_awake=m("cut_flip_16")/max(m("awake_flip_16"),1e-6),
                  reach_over_awake={s:m(f"{s}_first")/max(m("awake_first"),1e-6) for s in ("sedated","cut","quiet")})
    checks["forecast_met"] = dict(seed_before=checks["seed_before_zero"],reseed=checks["reseed_zero_before_first"] and checks["reseed_later"]>.7,
                                  dose=checks["dose_rises"] and FORECAST["four_bits"][0]<checks["four_bits_over_one"]<FORECAST["four_bits"][1],
                                  cut=checks["cut_anywhere_over_awake"]>FORECAST["cut_anywhere_min"] and checks["reach_over_awake"]["cut"]<FORECAST["reach_max"],
                                  sedated=checks["reach_over_awake"]["sedated"]<FORECAST["reach_max"])
    mine = {p:r for p,r in rows.items() if p.split(":")[1]=="machine"}
    groups = {}
    for p,r in mine.items():
        groups.setdefault(r["digest"],[]).append(p)
    reps = [g[0] for g in groups.values()]
    bits = {p:np.unpackbits(np.frombuffer(base64.b64decode(mine[p]["state"]),dtype=np.uint8)) for p in reps}
    held = {p:np.array(mine[p]["held"]) for p in reps}
    pairs = [dict(processors=[mine[p]["processor"],mine[q]["processor"]],share_of_units_differing=float((bits[p]!=bits[q]).mean()),
                  modules_decided=float(((held[p]!=held[q])&(held[p]>=0)&(held[q]>=0)).sum(axis=1).mean())) for i,p in enumerate(reps) for q in reps[i+1:]]
    machines = dict(replays=len(mine),distinct_final_states=len(groups),
                    replays_by_processor_and_state={f"{mine[g[0]]['processor']}:{d[:8]}":len(g) for d,g in groups.items()},between_states=pairs)
    return dict(sources=SOURCES,inputs=ids,by_case=table,dose_law=law,ceiling=ceiling,checks=checks,forecast=FORECAST,across_machines=machines,
                scope="Eight linked self-tuned modules of 256 units, 64 prepared states per network, three networks, two replays of "
                      "1,024 steps from each state; readings 1,023 steps after the common state unless a lag is given. The clock bit "
                      "is the low bit of a nanosecond interval on the node, kept when two successive intervals disagree; it differs "
                      "between two replays half of the time. The saturating law uses only the one-bit reading and the ceiling.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
