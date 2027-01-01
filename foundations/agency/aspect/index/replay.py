"""Replay a system twice from one complete state: what differs? The computing nodes themselves are the specimen."""
import base64
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import wake

HERE = Path(__file__).parent
NAME = "agency-index-replay-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"replay.py":sha(HERE/"replay.py"),"wake.py":sha(HERE/"wake.py")}
TRIALS,BURN,WINDOW,LAGS = 64,256,1024,(128,511,1023)
COUNT,UNITS,n = wake.COUNT,wake.UNITS,wake.COUNT*wake.UNITS
# Supplies. seeded: both replays draw the same seeded noise. other_seed: different seeds (the ceiling). seed_once: one seed taken
# from the kernel at the start of each replay, then a deterministic generator. kernel: every sample from the kernel. clock_N: the
# same seeded noise in both replays, except that N times per step the low bit of a measured time interval on this machine decides
# whether one sample is reversed; clock_first does that once, at the first step. machine: seeded, stored for comparison across
# processes and machines.
# Written before the run: seeded gives exactly zero in every network. clock_first gives between a quarter and the whole of the
# reading of one deliberate reversal (0.3 to 0.9 modules of eight) if the clock bit is near a fair coin. No forecast for machine.


def clock_bit(stats):
    """Low bit of a short measured interval, debiased by comparing two intervals."""
    while True:
        a = time.perf_counter_ns()
        for _ in range(64):
            pass
        b = time.perf_counter_ns()
        for _ in range(64):
            pass
        c = time.perf_counter_ns()
        stats[0] += 1
        stats[1] += (b-a)&1
        if ((b-a)&1)!=((c-b)&1):
            stats[2] += 1
            stats[3] += (b-a)&1
            return (b-a)&1


def gaussian(raw):
    u = np.frombuffer(raw,dtype=np.uint32).astype(np.float64).reshape(2,-1)
    return (np.sqrt(-2*np.log((u[0]+1)/2**32))*np.cos(2*np.pi*u[1]/2**32)).astype(np.float32)


def prepared(seed):
    rng,noise = np.random.default_rng([20270800+seed,0]),np.random.default_rng([20270800+seed,1])
    xi,inside,between,unit = wake.build(rng)
    W,gain = inside+between,np.ones(n,np.float32)
    x,a = noise.choice((-1.,1.),size=(wake.TUNERS,n)).astype(np.float32),np.zeros((wake.TUNERS,n),np.float32)
    for t in range(wake.TUNE):
        h = gain*(x@W.T)-wake.FATIGUE*a+wake.LEVEL*noise.standard_normal((wake.TUNERS,n),dtype=np.float32)+1e-9
        y = np.where(h>=0,1.,-1.).astype(np.float32)
        gain = np.clip(gain*np.exp(wake.RATE*np.sign((y!=x).mean(axis=0)-wake.TARGET)),.01,100.).astype(np.float32)
        x,a = y,a+(y-a)/wake.TAU
    x,a = noise.choice((-1.,1.),size=(TRIALS,n)).astype(np.float32),np.zeros((TRIALS,n),np.float32)
    def step(x,a,z):
        h = gain*(x@W.T)-wake.FATIGUE*a+wake.LEVEL*z+1e-9
        y = np.where(h>=0,1.,-1.).astype(np.float32)
        return y,a+(y-a)/wake.TAU
    for t in range(BURN):
        x,a = step(x,a,noise.standard_normal((TRIALS,n),dtype=np.float32))
    def held(x):
        o = np.einsum("tmu,mpu->tmp",x.reshape(TRIALS,COUNT,UNITS),xi)/UNITS
        return np.abs(o).argmax(axis=2),np.abs(o).max(axis=2)>wake.NEAR
    return x,a,step,held


def replay(x,a,step,held,supply,seed,which,stats):
    base = np.random.default_rng([20270800+seed,2])
    place = np.random.default_rng([20270800+seed,3])
    if supply=="other_seed":
        base = np.random.default_rng([20270800+seed,4+which])
    if supply=="seed_once":
        base = np.random.default_rng(int.from_bytes(os.urandom(16),"little"))
    doses = dict(clock_first=1,clock_1=1,clock_64=64).get(supply,0)
    out = {}
    for t in range(WINDOW):
        z = gaussian(os.urandom(8*TRIALS*n)).reshape(TRIALS,n) if supply=="kernel" else base.standard_normal((TRIALS,n),dtype=np.float32)
        if doses and (supply!="clock_first" or t==0):
            for _ in range(doses):   # the place is the same in both replays; only the measured bit is not
                sites = place.integers(n if supply!="clock_first" else UNITS,size=TRIALS)
                for r in range(TRIALS):
                    if clock_bit(stats):
                        z[r,sites[r]] *= -1
        x,a = step(x,a,z)
        if t in LAGS:
            out[t] = (held(x),x.copy())
    return out


def run(part):
    seed,supply = part.split(":")[:2]
    seed = int(seed)
    x,a,step,held = prepared(seed)
    stats = [0,0,0,0]
    one,two = (replay(x.copy(),a.copy(),step,held,supply,seed,w,stats) for w in (0,1))
    row = {}
    for t in LAGS:
        (ia,na),xa = one[t]
        (ib,nb),xb = two[t]
        differ = na&nb&(ia!=ib)
        row[f"modules_decided_{t}"] = float(differ.sum(axis=1).mean())
        row[f"units_differing_{t}"] = float((xa!=xb).mean())
    row["replays_identical"] = bool(all((one[t][1]==two[t][1]).all() for t in LAGS))
    if stats[0]:
        row.update(clock_raw_ones=stats[1]/stats[0],clock_kept=stats[2]/stats[0],clock_kept_ones=stats[3]/max(stats[2],1),clock_draws=stats[0])
    final = one[LAGS[-1]]
    row["digest"] = hashlib.sha256(final[1].tobytes()).hexdigest()
    if supply=="machine":   # the state itself, so that replays on other machines can be compared unit by unit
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
    supplies = sorted({p.split(":")[1] for p in rows if p.split(":")[1]!="machine"})
    fields = [f"modules_decided_{t}" for t in LAGS]+[f"units_differing_{t}" for t in LAGS]
    table = {}
    for s in supplies:
        mine = [r for p,r in rows.items() if p.split(":")[1]==s]
        table[s] = dict(networks=len(mine),**{f:float(np.mean([r[f] for r in mine])) for f in fields},
                        every_replay_identical=all(r["replays_identical"] for r in mine),
                        **{k:float(np.mean([r[k] for r in mine])) for k in ("clock_raw_ones","clock_kept","clock_kept_ones") if k in mine[0]})
    machines = {}
    for seed in sorted({p.split(":")[0] for p in rows if p.split(":")[1]=="machine"}):
        mine = {p:r for p,r in rows.items() if p.startswith(f"{seed}:machine")}
        digests = sorted({r["digest"] for r in mine.values()})
        bits = {p:np.unpackbits(np.frombuffer(base64.b64decode(r["state"]),dtype=np.uint8)) for p,r in mine.items()}
        held = {p:np.array(r["held"]) for p,r in mine.items()}
        first = sorted(mine)[0]
        machines[seed] = dict(replays=len(mine),processors=sorted({r["processor"] for r in mine.values()}),distinct_final_states=len(digests),
                              by_processor={q:sorted({r["digest"][:8] for r in mine.values() if r["processor"]==q}) for q in {r["processor"] for r in mine.values()}},
                              largest_share_of_units_differing=float(max((bits[p]!=bits[first]).mean() for p in mine)),
                              largest_modules_decided=float(max(((held[p]!=held[first])&(held[p]>=0)&(held[first]>=0)).sum(axis=1).mean() for p in mine)),
                              within_process_identical=all(r["replays_identical"] for r in mine.values()))
    return dict(sources=SOURCES,inputs=ids,by_supply=table,across_processes_and_machines=machines,
                scope="Eight linked self-tuned modules of 256 units, 64 prepared states per network, two replays of 1,024 steps from "
                      "each state. Modules decided: modules in which both replays are near a stored pattern and the patterns differ. "
                      "The clock bit is the low bit of a nanosecond interval on the node, kept only when two successive intervals "
                      "disagree. Machine rows repeat the seeded replay in separate jobs with one numerical thread and compare the "
                      "final states; the processor label is a hash and does not name the model.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
