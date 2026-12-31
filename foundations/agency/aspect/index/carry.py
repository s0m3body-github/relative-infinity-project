"""What does a loop carry? Identity of a reversed outcome and memory of an input, beside the return readings."""
import json
from math import log2,pi,sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-carry-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"carry.py":sha(HERE/"carry.py")}
K,BETWEEN,GAIN = 8,.25,1.
SENSE,DELAY,DRIVE,STRENGTH = .5,24,.5,.5
BURN,WINDOW,NETWORKS,SEED,SHORT,LATE = 128,512,3,20270109,4,64
CHOICES,LAGS = 8,(8,32,128,511)
BASE = dict(n=512,layers=8,plan="modular",recurrent=1.,factor=1.,world=1,noise=1.,seizure=0.,release=1.,noisy="all")
SYSTEMS = {
 "awake":{},"sedated":dict(factor=.5),"deep":dict(factor=.25),"seizure":dict(seizure=3.),"noiseless":dict(noise=0.),
 "no_outside_loop":dict(world=0),"release_half":dict(release=.5),"release_0_36":dict(release=.36),
 "size_128":dict(n=128,layers=2),"size_2048":dict(n=2048,layers=32),"size_2048_internal":dict(n=2048,layers=32,world=0),
 "size_128_internal":dict(n=128,layers=2,world=0),
 "forward_only":dict(plan="layered",recurrent=0.),"recurrent_2":dict(plan="layered",recurrent=.02),
 "recurrent_10":dict(plan="layered",recurrent=.1),"recurrent_25":dict(plan="layered",recurrent=.25),
 "recurrent_10_internal":dict(plan="layered",recurrent=.1,world=0),"recurrent_25_internal":dict(plan="layered",recurrent=.25,world=0),
 "recurrent_100_internal":dict(plan="layered",recurrent=1.,world=0),
 "loop_2":dict(plan="loop",layers=2,world=0),"loop_4":dict(plan="loop",layers=4,world=0),"loop_8":dict(plan="loop",layers=8,world=0),
 "loop_16":dict(plan="loop",layers=16,world=0),"loop_32":dict(plan="loop",layers=32,world=0),
 "loop_8_quiet":dict(plan="loop",layers=8,world=0,noise=.2),"loop_32_quiet":dict(plan="loop",layers=32,world=0,noise=.2),
 "awake_quiet":dict(noise=.2),"sampled_stack":dict(plan="loop",layers=8,world=0,noisy="last"),
}
TIERS = {"awake":3,"sedated":2,"deep":1,"seizure":1,"noiseless":0}
READINGS = ("late_return_count","duration_weighted_returns","mean_return_time","identity_carried","identity_carried_late",
            "input_remembered","input_remembered_late")


def build(s,rng):
    n,size = s["n"],s["n"]//s["layers"]
    W = np.zeros((n,n))
    for i in range(n):
        home = i//size
        for _ in range(K):
            if s["plan"]=="modular":
                m = (home+rng.integers(1,s["layers"]))%s["layers"] if rng.random()<BETWEEN else home
            elif s["plan"]=="loop":
                m = (home-1)%s["layers"]
            elif rng.random()<s["recurrent"]:
                m = rng.integers(s["layers"])
            elif home:
                m = home-1
            else:
                continue
            W[i,m*size+rng.integers(size)] += rng.normal()*GAIN/sqrt(K)
    return W,size


def classify(X,y):
    """Nearest class mean on standardised features, trained on even trials and tested on odd ones."""
    X = (X-X.mean(axis=0))/(X.std(axis=0)+1e-9)
    train = np.arange(len(y))%2==0
    means = np.stack([X[train&(y==c)].mean(axis=0) for c in range(CHOICES)])
    guess = ((X[~train,None,:]-means[None])**2).sum(axis=2).argmin(axis=1)
    return float((guess==y[~train]).mean())


def network(name,rng,noise):
    s = dict(BASE,**SYSTEMS[name])
    W,size = build(s,rng)
    n,io = s["n"],min(64,size)
    trials = 240 if n<=512 else 96
    A = rng.normal(size=(io,io))
    bias = 1.e-6*rng.normal(size=n)
    target = np.zeros(n)
    target[:io] = DRIVE
    noisy = np.ones(n)
    if s["noisy"]=="last":
        noisy[:-size] = 0
    lost = sqrt((1-s["release"])/s["release"])*np.sqrt((W**2).sum(axis=1))     # per-synapse release failures as their Gaussian limit
    layer = np.arange(n)//size
    def stepper(batch,phase):
        def step(x,buf,z,z2,t):
            h = s["factor"]*((x@W.T)+lost*z2)+bias+noisy*s["noise"]*STRENGTH*z+target*np.sin(2*pi*t/32+phase)+s["seizure"]*np.sin(2*pi*t/8)
            h[:,:io] += s["factor"]*s["world"]*SENSE*buf[t%DELAY]
            x = np.where(h>=0,1.,-1.)
            buf[t%DELAY] = x[:,-io:]@A.T/sqrt(io)
            return x
        return step
    def burn():
        phase = noise.uniform(0,2*pi,size=(trials,1))
        step = stepper(trials,phase)
        a,buf = noise.choice((-1.,1.),size=(trials,n)),np.zeros((DELAY,trials,io))
        for t in range(BURN):
            a = step(a,buf,noise.normal(size=(trials,n)),noise.normal(size=(trials,n)),t)
        return a,buf,phase
    out = dict(units=float(n))
    # CHOICES copies share all later noise with a base copy. Each has one earlier outcome reversed at its own fixed unit.
    a,buf,phase = burn()
    copies = CHOICES+1
    x,bufs = np.tile(a,(copies,1)),np.tile(buf,(1,copies,1))
    step = stepper(copies*trials,np.tile(phase,(copies,1)))
    pool = np.flatnonzero(noisy)
    sites = noise.choice(pool,CHOICES,replace=False)
    count,duration,identity = np.zeros(CHOICES*trials),np.zeros(CHOICES*trials),{}
    own = np.repeat(sites,trials)
    label = np.repeat(np.arange(CHOICES),trials)
    for t in range(WINDOW):
        z,z2 = np.tile(noise.normal(size=(trials,n)),(copies,1)),np.tile(noise.normal(size=(trials,n)),(copies,1))
        if t==0:
            for c,site in enumerate(sites):
                z[(c+1)*trials:(c+2)*trials,site] *= -1
        x = step(x,bufs,z,z2,BURN+t)
        diff = x[trials:]!=np.tile(x[:trials],(CHOICES,1))
        back = diff[np.arange(len(own)),own]
        if t>SHORT:
            duration += t*back
        if t>LATE:
            count += back
        if t in LAGS:
            by_layer = np.stack([diff[:,layer==m].mean(axis=1) for m in range(s["layers"])],axis=1)
            feats = np.concatenate([by_layer,diff[:,sites]*1.],axis=1)
            order = noise.permutation(len(label))
            identity[t] = classify(feats[order],label[order]) if s["noise"] else 1/CHOICES
    bits = lambda acc:log2(CHOICES)*max(0.,(acc-1/CHOICES)/(1-1/CHOICES))
    out.update(late_return_count=float(count.mean()),duration_weighted_returns=float(duration.mean()),
               mean_return_time=float(duration.sum()/max(1.,count.sum())),
               identity_carried=float(np.mean([bits(v) for v in identity.values()])),identity_carried_late=bits(identity[LAGS[-1]]),
               **{f"identity_accuracy_at_{t}":v for t,v in identity.items()})
    # One of CHOICES input patterns is forced on the input units for one step. A reader of the whole state names it later.
    a,buf,phase = burn()
    step = stepper(trials,phase)
    patterns = rng.choice((-1.,1.),size=(CHOICES,io))
    label = noise.integers(CHOICES,size=trials)
    project = rng.normal(size=(n,48))/sqrt(n)
    remembered = {}
    a[:,:io] = patterns[label]
    for t in range(1,WINDOW):
        a = step(a,buf,noise.normal(size=(trials,n)),noise.normal(size=(trials,n)),BURN+t)
        if t in LAGS:
            remembered[t] = classify(a@project,label)
    out.update(input_remembered=float(np.mean([bits(v) for v in remembered.values()])),input_remembered_late=bits(remembered[LAGS[-1]]),
               **{f"input_accuracy_at_{t}":v for t,v in remembered.items()})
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
    known = [s for s in TIERS if s in rows]
    order = {r:tau([TIERS[s] for s in known],[round(rows[s][r]/(.05*rows["awake"][r] or 1.)) if rows["awake"][r] else rows[s][r]
                                               for s in known]) for r in READINGS}
    loops = {s:{r:rows[s][r] for r in READINGS} for s in sorted(rows) if s.startswith("loop_")}
    return dict(sources=SOURCES,inputs=ids,readings={s:{r:z[r] for r in READINGS} for s,z in rows.items()},
                rank_agreement_with_tiers=order,loop_length=loops,chance_accuracy=1/CHOICES,bits_available=log2(CHOICES),raw=rows,
                scope="Identity carried: eight copies each reverse one outcome at their own unit, and a nearest-mean reader names the unit "
                      "from the layer profile of the difference and the eight origin units. Input remembered: a reader of 48 random "
                      "projections of one copy names which of eight input patterns was forced earlier. Bits are scaled from accuracy "
                      "and are not mutual information. Release failures enter as their Gaussian limit. Systems are caricatures.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
