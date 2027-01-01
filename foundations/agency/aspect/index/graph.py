"""Can the wiring diagram alone say which modules keep a chance event after its entry point is reset?"""
import json
from math import sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-graph-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"graph.py":sha(HERE/"graph.py")}
UNITS,STORED,K,TAU,FATIGUE,LEVEL,SHARE,TARGET,NEAR,LINK = 256,8,8,16,1.,1.,.5,.16,.5,.3
TUNE,RATE,TUNERS,TRIALS,BURN,EVENT,ERASE,AFTER,GRAPHS = 3000,.02,24,24,1024,64,512,3584,4
DEGREES = (.5,1.,1.5,2.,3.,4.)
COUNTS = (32,64)
# Written before the run. Each ordered pair of modules is linked with probability degree/(modules-1), every link with strength 0.3.
# For 64 steps module 0 alone receives unrelated noise; 512 steps after the start its state is reset to the undisturbed copy.
# Predicted set, from the diagram alone: the modules that lie on a closed path reachable from module 0, and all modules
# downstream of such a path. (0) Modules that module 0 cannot reach differ in no unit: a check of the code. (1) At the last step
# the share of differing units in the predicted set is at least five times that in the reachable modules outside it. (2) Across
# the graphs of 32 modules the modules holding a different pattern at the last step correlate with the size of the predicted
# set at 0.7 or more. (3) The modules held at mean degree 0.5 are below a tenth of those at mean degree 3.
FORECAST = dict(inside_over_outside=5.,correlation=.7,sparse_share=.1)


def reachable(adj,start):
    """Modules reachable from the start set along at least one link. adj[b] lists the modules b drives."""
    seen,todo = set(),list(start)
    while todo:
        for m in adj[todo.pop()]:
            if m not in seen:
                seen.add(m)
                todo.append(m)
    return seen


def predicted(count,drives):
    adj = [[a for a in range(count) if drives[a,b]] for b in range(count)]
    reach = reachable(adj,[0])
    on_loop = {m for m in reach|{0} if m in reachable(adj,[m]) and (m in reach)}
    return sorted(reach),sorted(on_loop|reachable(adj,on_loop))


def network(count,degree,rng,noise):
    xi = rng.choice((-1.,1.),size=(count,STORED,UNITS)).astype(np.float32)
    scale = sqrt(UNITS/STORED)/UNITS
    inside = np.zeros((count,UNITS,UNITS),np.float32)
    for a in range(count):
        H = xi[a].T@xi[a]*scale
        np.fill_diagonal(H,0)
        R = np.zeros((UNITS,UNITS),np.float32)
        for i in range(UNITS):
            R[i,rng.choice(UNITS,K,replace=False)] = rng.normal(size=K)/sqrt(K)
        inside[a] = SHARE*H+(1-SHARE)*R
    drives = rng.random((count,count))<degree/(count-1)   # drives[a,b]: module b drives module a
    np.fill_diagonal(drives,False)
    links = [(a,b,(LINK*SHARE*scale*(xi[a].T@xi[b][rng.permutation(STORED)])).astype(np.float32))
             for a in range(count) for b in range(count) if drives[a,b]]
    inside_t = np.ascontiguousarray(inside.transpose(0,2,1))
    gain = np.ones((count,UNITS),np.float32)
    def step(x,a,z):
        h = np.matmul(x.transpose(1,0,2),inside_t).transpose(1,0,2)
        for target,source,M in links:
            h[:,target] += x[:,source]@M.T
        h = gain*h-FATIGUE*a+LEVEL*z+1e-9
        y = np.where(h>=0,1.,-1.).astype(np.float32)
        return y,a+(y-a)/TAU
    size = lambda trials:(trials,count,UNITS)
    x,a = noise.choice((-1.,1.),size=size(TUNERS)).astype(np.float32),np.zeros(size(TUNERS),np.float32)
    for t in range(TUNE):
        y,a = step(x,a,noise.standard_normal(size(TUNERS),dtype=np.float32))
        gain = np.clip(gain*np.exp(RATE*np.sign((y!=x).mean(axis=0)-TARGET)),.01,100.).astype(np.float32)
        x = y
    def held(x):
        o = np.einsum("tmu,mpu->tmp",x,xi)/UNITS
        return np.abs(o).argmax(axis=2),np.abs(o).max(axis=2)>NEAR
    xa,aa = noise.choice((-1.,1.),size=size(TRIALS)).astype(np.float32),np.zeros(size(TRIALS),np.float32)
    for t in range(BURN):
        xa,aa = step(xa,aa,noise.standard_normal(size(TRIALS),dtype=np.float32))
    xb,ab,xc,ac = xa.copy(),aa.copy(),xa.copy(),aa.copy()
    def differ(xa,xb):
        (ia,na),(ib,nb) = held(xa),held(xb)
        return (na&nb&(ia!=ib)).mean(axis=0),(xa!=xb).mean(axis=(0,2))
    before = None
    for t in range(ERASE+AFTER):
        if t==ERASE:
            before = differ(xa,xb)
            xb[:,0],ab[:,0] = xa[:,0],aa[:,0]
        za = noise.standard_normal(size(TRIALS),dtype=np.float32)
        zb = za
        if t<EVENT:
            zb = za.copy()
            zb[:,0] = noise.standard_normal((TRIALS,UNITS),dtype=np.float32)
        xa,aa = step(xa,aa,za)
        xb,ab = step(xb,ab,zb)
        xc,ac = step(xc,ac,noise.standard_normal(size(TRIALS),dtype=np.float32))
    after,free = differ(xa,xb),differ(xa,xc)
    reach,loop = predicted(count,drives)
    return dict(links=int(drives.sum()),reachable=reach,predicted=loop,
                pattern_before=before[0].tolist(),units_before=before[1].tolist(),
                pattern_after=after[0].tolist(),units_after=after[1].tolist(),
                pattern_unrelated=free[0].tolist(),units_unrelated=free[1].tolist())


def run(part):
    seed,count,degree = part.split(":")
    return [network(int(count),float(degree),np.random.default_rng([20271300+int(seed),i,int(count),int(10*float(degree))]),
                    np.random.default_rng([20271400+int(seed),i,int(count),int(10*float(degree))])) for i in range(GRAPHS)]


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    graphs = [dict(g,modules=int(p.split(":")[1]),degree=float(p.split(":")[2])) for (p,),r in sorted(data.items()) for g in r["row"]]
    table,pool = {},dict(inside=[],outside=[],unreachable=[])
    for g in graphs:
        n,u = g["modules"],np.array(g["units_after"])
        loop,reach = set(g["predicted"]),set(g["reachable"])
        g["held"] = float(np.sum(g["pattern_after"]))
        g["held_before"] = float(np.sum(g["pattern_before"]))
        g["ceiling"] = float(np.sum(g["pattern_unrelated"]))
        pool["inside"] += [u[m] for m in loop]
        pool["outside"] += [u[m] for m in reach-loop if m!=0]
        pool["unreachable"] += [u[m] for m in range(n) if m not in reach and m!=0]
    for n in COUNTS:
        for d in DEGREES:
            mine = [g for g in graphs if g["modules"]==n and g["degree"]==d]
            table[f"{n}:{d}"] = dict(graphs=len(mine),predicted=float(np.mean([len(g["predicted"]) for g in mine])),
                                     reachable=float(np.mean([len(g["reachable"]) for g in mine])),
                                     held=float(np.mean([g["held"] for g in mine])),held_before_reset=float(np.mean([g["held_before"] for g in mine])),
                                     ceiling=float(np.mean([g["ceiling"] for g in mine])),
                                     graphs_with_a_predicted_set=int(sum(bool(g["predicted"]) for g in mine)),
                                     held_where_none_is_predicted=float(np.mean([g["held"] for g in mine if not g["predicted"]] or [0.])))
    corr = {n:float(np.corrcoef([len(g["predicted"]) for g in graphs if g["modules"]==n],[g["held"] for g in graphs if g["modules"]==n])[0,1]) for n in COUNTS}
    mean = {k:float(np.mean(v)) if v else None for k,v in pool.items()}
    checks = dict(units_differing=mean,modules_pooled={k:len(v) for k,v in pool.items()},largest_unreachable=float(max(pool["unreachable"] or [0.])),
                  inside_over_outside=mean["inside"]/max(mean["outside"] or 0.,1e-9),correlation=corr,
                  sparse_share=table["32:0.5"]["held"]/max(table["32:3.0"]["held"],1e-9))
    checks["forecast_met"] = dict(zero=checks["largest_unreachable"]==0,inside=checks["inside_over_outside"]>=FORECAST["inside_over_outside"],
                                  correlation=corr[32]>=FORECAST["correlation"],sparse=checks["sparse_share"]<FORECAST["sparse_share"])
    return dict(sources=SOURCES,inputs=ids,table=table,checks=checks,forecast=FORECAST,
                graphs=[dict({k:g[k] for k in ("modules","degree","links","held","held_before","ceiling")},predicted=len(g["predicted"]),reachable=len(g["reachable"])) for g in graphs],
                scope="Self-tuned modules of 256 units and eight patterns, noise 1, linked at random with a given mean number of incoming "
                      "links, each of strength 0.3. Module 0 receives unrelated noise for 64 steps and is reset to the undisturbed copy "
                      "512 steps after the start; readings are 3,584 steps after the reset. Held: modules holding a different pattern. "
                      "Predicted: modules on a closed path reachable from module 0, and all modules downstream of one. Ceiling: modules "
                      "differing under unrelated noise everywhere. Three seeds of four graphs, 24 trials each.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
