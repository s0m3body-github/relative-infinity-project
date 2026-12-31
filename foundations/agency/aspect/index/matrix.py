"""A matrix of alternative index definitions against systems: every definition is read off every system."""
import json
from math import log2,pi,sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-matrix-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"matrix.py":sha(HERE/"matrix.py")}
SIZE,MODULES,K,BETWEEN,GAIN = 64,8,8,.25,1.
SENSE,DELAY,DRIVE,STRENGTH = .5,24,.5,.5
BURN,WINDOW,TRIALS,NETWORKS = 128,512,600,3
SEED,SHORT,LATE = 20270108,4,64
PULSE,PROBE,PROBED = 32,64,40
SITES,LAGS,RECORD_TRIALS,RIDGE = 6,(4,16,64,256),1200,10.
BASE = dict(plan="modular",factor=1.,world=1,noisy=1.,seizure=0.,half=0,cut=0,recurrent=1.,out=MODULES-2)
SYSTEMS = {
 "awake":{},"sedated":dict(factor=.5),"deep":dict(factor=.25),"no_outside_loop":dict(world=0),
 "seizure":dict(seizure=3.),"one_hemisphere":dict(half=1),"callosal_cut":dict(cut=1),
 "noiseless":dict(noisy=0.),"self_loops":dict(plan="self"),
 "ring":dict(plan="ring",out=7),"lattice":dict(plan="lattice",out=7),"forward_only":dict(plan="layered",recurrent=0.,out=7),
 "recurrent_2_percent":dict(plan="layered",recurrent=.02,out=7),"recurrent_10_percent":dict(plan="layered",recurrent=.1,out=7),
 "recurrent_50_percent":dict(plan="layered",recurrent=.5,out=7),"layer_loop":dict(plan="loop",out=7),
 "sampled_stack":dict(plan="loop",noisy=-1.,out=7),"rare_noise":dict(noisy=8/512),
 "sampled_stack_no_feedback":dict(plan="layered",recurrent=0.,noisy=-1.,world=0,out=7),
}
# Ordered tiers for the rows with clinical ground truth or a value fixed by the author's premise.
TIERS = {"awake":3,"one_hemisphere":3,"callosal_cut":3,"sedated":2,"deep":1,"seizure":1,"noiseless":0,"self_loops":0}
DEFINITIONS = ("duration_weighted_returns","late_return_count","mean_return_time","surviving_fraction","share_decided_by_open_outcome",
               "spread_at_end","evoked_complexity","evoked_late_extent","record_in_output","record_in_output_late","entered_times_record")


def build(s,rng):
    n = SIZE*MODULES
    W = np.zeros((n,n))
    w = lambda:rng.normal()*GAIN/sqrt(K)
    for i in range(n):
        home = i//SIZE
        for _ in range(K):
            if s["plan"]=="self":
                j = i
            elif s["plan"]=="modular":
                m = (home+rng.integers(1,MODULES))%MODULES if rng.random()<BETWEEN else home
                j = m*SIZE+rng.integers(SIZE)
            elif s["plan"]=="ring":
                j = (i+rng.choice((-1,1))*rng.integers(1,9))%n
            elif s["plan"]=="lattice":
                r,c = divmod(i,32)
                j = ((r+rng.integers(-2,3))%16)*32+(c+rng.integers(-2,3))%32
            elif s["plan"]=="loop":
                j = ((home-1)%MODULES)*SIZE+rng.integers(SIZE)
            elif rng.random()<s["recurrent"]:
                j = rng.integers(n)
            elif home:
                j = (home-1)*SIZE+rng.integers(SIZE)
            else:
                continue
            W[i,j] += w()
    module = np.arange(n)//SIZE
    if s["cut"]:
        W[(module[:,None]%2)!=(module[None,:]%2)] = 0
    alive = np.ones(n,bool)
    if s["half"]:
        alive = module%2==0
        W[~alive] = 0
        W[:,~alive] = 0
    noisy = np.zeros(n)
    if s["noisy"]==-1:
        noisy[s["out"]*SIZE:(s["out"]+1)*SIZE] = 1
    elif s["noisy"]>=1:
        noisy[:] = 1
    elif s["noisy"]>0:
        noisy[rng.choice(n,int(round(s["noisy"]*n)),replace=False)] = 1
    return W,alive,noisy*alive


def phrases(bits):
    seen,word,count = set(),b"",0
    for i in range(len(bits)):
        word += bits[i:i+1]
        if word not in seen:
            seen.add(word)
            count += 1
            word = b""
    return count


def network(name,rng,noise):
    s = dict(BASE,**SYSTEMS[name])
    W,alive,noisy = build(s,rng)
    n = len(W)
    out_units = slice(s["out"]*SIZE,(s["out"]+1)*SIZE)
    A = rng.normal(size=(SIZE,SIZE))
    bias = 1.e-6*rng.normal(size=n)
    target = np.zeros(n)
    target[:SIZE] = DRIVE
    def simulate(trials):
        phase = noise.uniform(0,2*pi,size=(trials,1))
        def step(x,buf,z,t):
            h = s["factor"]*(x@W.T)+bias+noisy*STRENGTH*z+target*np.sin(2*pi*t/32+phase)+s["seizure"]*np.sin(2*pi*t/8)
            h[:,:SIZE] += s["factor"]*s["world"]*SENSE*buf[t%DELAY]
            x = np.where(h>=0,1.,-1.)*alive
            buf[t%DELAY] = x[:,out_units]@A.T/sqrt(SIZE)
            return x
        a,buf = noise.choice((-1.,1.),size=(trials,n))*alive,np.zeros((DELAY,trials,SIZE))
        for t in range(BURN):
            a = step(a,buf,noise.normal(size=(trials,n)),t)
        return step,a,buf
    out = dict(units=float(alive.sum()),noisy_share=float(noisy.sum()/alive.sum()))
    # Paired copies with one open outcome reversed.
    step,a,buf = simulate(TRIALS)
    b,bufb,rows = a.copy(),buf.copy(),np.arange(TRIALS)
    pool = np.flatnonzero(noisy)
    site = noise.choice(pool,TRIALS) if len(pool) else np.zeros(TRIALS,int)
    used,duration,count,won = 0.,np.zeros(TRIALS),np.zeros(TRIALS),np.zeros(TRIALS,bool)
    for t in range(WINDOW):
        za = noise.normal(size=(TRIALS,n))
        zb = za.copy()
        if t==0:
            zb[rows,site] *= -1
        a,b = step(a,buf,za,BURN+t),step(b,bufb,zb,BURN+t)
        back = (a!=b)[rows,site]
        if t==0:
            used = float(back.mean())
        if t>SHORT:
            duration += t*back
        if t>LATE:
            count += back
            won |= back
    out.update(duration_weighted_returns=float(duration.mean()),late_return_count=float(count.mean()),
               mean_return_time=float(duration.sum()/max(1.,((duration>0)*1.).sum())),surviving_fraction=float(won.mean()),
               share_decided_by_open_outcome=used*out["noisy_share"],spread_at_end=float((a!=b).sum(axis=1).mean()/alive.sum()))
    # Response to a pulse of reversed units: the complexity analogue.
    step,a,buf = simulate(PROBED)
    b,bufb = a.copy(),buf.copy()
    hit = np.flatnonzero(alive)[2*SIZE//(2 if s["half"] else 1):][:PULSE]
    b[:,hit] *= -1
    frames = np.zeros((PROBED,PROBE,n),bool)
    for t in range(PROBE):
        z = noise.normal(size=(PROBED,n))
        a,b = step(a,buf,z,BURN+t),step(b,bufb,z,BURN+t)
        frames[:,t] = a!=b
    frames = frames[:,:,alive]
    out.update(evoked_complexity=float(np.mean([phrases(f.astype(np.uint8).tobytes())*log2(f.size)/f.size for f in frames])),
               evoked_late_extent=float(np.mean([f[-16:].any(axis=0).mean() for f in frames])))
    # What the system's own output units hold about one earlier open outcome, read from a single copy.
    step,a,buf = simulate(RECORD_TRIALS)
    sites = noise.choice(pool,SITES,replace=False) if len(pool)>=SITES else pool
    held,kept = {lag:[] for lag in LAGS},None
    for t in range(max(LAGS)+1):
        z = noise.normal(size=(RECORD_TRIALS,n))
        if t==0:
            kept = np.sign(z[:,sites])
        a = step(a,buf,z,BURN+t)
        if t in LAGS:
            X = np.concatenate([a[:,out_units],np.ones((RECORD_TRIALS,1))],axis=1)
            half = RECORD_TRIALS//2
            coef = np.linalg.solve(X[:half].T@X[:half]+RIDGE*np.eye(X.shape[1]),X[:half].T@kept[:half])
            held[t] = (np.sign(X[half:]@coef)==kept[half:]).mean(axis=0)-.5 if len(sites) else np.zeros(1)
    record = {lag:float(np.mean(v)) for lag,v in held.items()}
    out.update(record_in_output=float(np.mean(list(record.values()))),record_in_output_late=record[LAGS[-1]],
               entered_times_record=out["share_decided_by_open_outcome"]*float(np.mean(list(record.values()))),
               **{f"record_at_{lag}":v for lag,v in record.items()})
    return out


def run(part):
    nets = [network(part,np.random.default_rng([SEED,i]),np.random.default_rng([SEED,i,sum(map(ord,part))])) for i in range(NETWORKS)]
    return {k:float(np.mean([x[k] for x in nets])) for k in nets[0]}


def tau(x,y):
    c = d = tx = ty = 0
    for i in range(len(x)):
        for j in range(i):
            a,b = np.sign(x[i]-x[j]),np.sign(y[i]-y[j])
            if a and b:
                c,d = c+(a==b),d+(a!=b)
            elif a:
                ty += 1
            elif b:
                tx += 1
    return float((c-d)/sqrt((c+d+tx)*(c+d+ty))) if (c+d+tx)*(c+d+ty) else None


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    unit = rows["awake"]
    matrix = {name:{d:(z[d]/unit[d] if unit[d] else None) for d in DEFINITIONS} for name,z in rows.items()}
    known = list(TIERS)
    measured = [s for s in known if TIERS[s]]
    binned = lambda d,names:[round((matrix[s][d] or 0.)/.05) for s in names]
    order = {d:dict(all_tiered=tau([TIERS[s] for s in known],binned(d,known)),
                    clinical_only=tau([TIERS[s] for s in measured],binned(d,measured))) for d in DEFINITIONS}
    names = sorted(matrix)
    between = {a:{b:tau([matrix[s][a] or 0. for s in names],[matrix[s][b] or 0. for s in names]) for b in DEFINITIONS} for a in DEFINITIONS}
    return dict(sources=SOURCES,inputs=ids,unit="modular recurrent plan with outside loop, each definition divided by its awake value",
                matrix=matrix,rank_agreement_with_tiers=order,rank_agreement_between_definitions=between,tiers=TIERS,raw=rows,
                record_noise_floor="about 0.01 in accuracy for a single lag after averaging sites and networks",
                scope="Eleven candidate definitions read off nineteen systems of threshold units at one gain. No store. The record definitions "
                      "need no paired copy: a linear reader of the output units guesses the sign of one earlier open outcome. "
                      "Systems are caricatures. Tiers cover eight rows. The other eleven rows are read off and carry no ground truth.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
