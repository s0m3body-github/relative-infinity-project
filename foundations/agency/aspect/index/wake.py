"""Does holding decided content wear out the regime in which open outcomes decide it, and what kind of offline period restores it?"""
import json
from math import sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-wake-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"wake.py":sha(HERE/"wake.py")}
COUNT,UNITS,STORED,K,TAU,FATIGUE,LEVEL,SHARE,TARGET,LINK = 8,256,8,8,16,1.,1.,.5,.16,.3
TUNE,RATE,TUNERS,TRIALS,NETWORKS,NEAR = 3000,.02,24,96,2,.5
EVERY,BLOCK,DAYS,NIGHT,NEXT,PROBE = 64,512,4,1024,2,512   # an imprint every 64 steps; four blocks awake, a night, two more blocks
SLOW,MEMORY = .005,32   # rate of the gain rule run by one network on its own, and the steps over which a unit averages its flips
NIGHTS = ("wake","rest","tune","unlearn","unlearn_cut","unlearn_tune","scale")
# Written before the run, for imprint strength 0.05 without gain tuning awake. (1) The reading after four blocks awake is below
# half of the reading before. (2) A further night awake or at rest does not bring it above 0.6 of the start. (3) A night of
# unlearning brings it above 0.7 of the start. (4) Gain tuning awake does not keep it above 0.7 of the start.
FORECAST = dict(worn=.5,not_restored=.6,restored=.7,online_fails=.7)


def build(rng):
    n = UNITS*COUNT
    xi = rng.choice((-1.,1.),size=(COUNT,STORED,UNITS)).astype(np.float32)
    inside,between = np.zeros((n,n),np.float32),np.zeros((n,n),np.float32)
    scale = sqrt(UNITS/STORED)/UNITS
    for a in range(COUNT):
        A = slice(a*UNITS,(a+1)*UNITS)
        H = xi[a].T@xi[a]*scale
        np.fill_diagonal(H,0)
        R = np.zeros((UNITS,UNITS),np.float32)
        for i in range(UNITS):
            R[i,rng.choice(UNITS,K,replace=False)] = rng.normal(size=K)/sqrt(K)
        inside[A,A] = SHARE*H+(1-SHARE)*R
        for b in range(COUNT):
            if b!=a:
                between[A,b*UNITS:(b+1)*UNITS] = LINK*SHARE*scale/(COUNT-1)*(xi[a].T@xi[b][rng.permutation(STORED)])
    return xi,inside,between,SHARE*scale


class Net:
    """A batch of networks that share the wiring and each carry their own imprints, gains and flip averages."""
    def __init__(self,xi,inside,between,unit,gain,noise,rel,slots):
        self.xi,self.inside,self.between,self.unit,self.noise,self.rel = xi,inside,between,unit,noise,rel
        n = inside.shape[0]
        self.x = noise.choice((-1.,1.),size=(TRIALS,n)).astype(np.float32)
        self.a = np.zeros((TRIALS,n),np.float32)
        self.g = np.tile(gain,(TRIALS,1))
        self.r = np.full((TRIALS,n),TARGET,np.float32)
        self.V,self.c,self.k = np.zeros((TRIALS,slots,n),np.float32),np.zeros((TRIALS,slots),np.float32),0

    def copy(self):
        o = object.__new__(Net)
        o.__dict__.update(self.__dict__)
        for f in "xagrVc":
            setattr(o,f,getattr(self,f).copy())
        return o

    def step(self,z,links=True,tune=False):
        h = self.x@self.inside.T
        if links:
            h += self.x@self.between.T
        if self.k:   # imprints act inside each module only
            V = self.V[:,:self.k].reshape(TRIALS,self.k,COUNT,UNITS)
            p = np.einsum("tmu,tkmu->tkm",self.x.reshape(TRIALS,COUNT,UNITS),V)*self.c[:,:self.k,None]
            h += np.einsum("tkm,tkmu->tmu",p,V).reshape(TRIALS,-1)
        h = self.g*h-FATIGUE*self.a+LEVEL*z+1e-9
        y = np.where(h>=0,1.,-1.).astype(np.float32)
        if tune:
            self.r += ((y!=self.x)-self.r)/MEMORY
            self.g = np.clip(self.g*np.exp(SLOW*np.sign(self.r-TARGET)),.01,100.).astype(np.float32)
        self.x,self.a = y,self.a+(y-self.a)/TAU

    def imprint(self,sign):
        self.V[:,self.k],self.c[:,self.k] = self.x,sign*self.rel*self.unit
        self.k += 1

    def run(self,steps,sign=0.,links=True,tune=False):
        for t in range(steps):
            self.step(self.noise.standard_normal(self.x.shape,dtype=np.float32),links,tune)
            if sign and t%EVERY==EVERY-1:
                self.imprint(sign)

    def held(self):
        o = np.einsum("tmu,mpu->tmp",self.x.reshape(TRIALS,COUNT,UNITS),self.xi)/UNITS
        return np.abs(o).argmax(axis=2),np.abs(o).max(axis=2)>NEAR

    def probe(self):
        """Two copies with the wiring frozen; one noise sample in module 0 is reversed in the second."""
        A,B = self.copy(),self.copy()
        rows,site = np.arange(TRIALS),self.noise.integers(UNITS,size=TRIALS)
        near,switches,last = 0.,np.zeros(TRIALS),A.held()[0][:,0]
        for t in range(PROBE):
            za = self.noise.standard_normal(self.x.shape,dtype=np.float32)
            zb = za.copy()
            if t==0:
                zb[rows,site] *= -1
            A.step(za)
            B.step(zb)
            ia,na = A.held()
            near += float(na.mean())/PROBE
            switches += na[:,0]&(ia[:,0]!=last)
            last = np.where(na[:,0],ia[:,0],last)
        ib,nb = B.held()
        differ = na&nb&(ia!=ib)
        return dict(modules_decided=float(differ.sum(axis=1).mean()),origin_decided=float(differ[:,0].mean()),
                    time_near_a_pattern=near,switches=float(switches.mean()),units_differing=float((A.x!=B.x).mean()),
                    mean_gain=float(self.g.mean()),imprint_sum=float(self.c[:,:self.k].sum(axis=1).mean()/self.unit) if self.k else 0.)


def network(rel,online,rng,noise):
    xi,inside,between,unit = build(rng)
    n = inside.shape[0]
    W,gain = inside+between,np.ones(n,np.float32)
    x,a = noise.choice((-1.,1.),size=(TUNERS,n)).astype(np.float32),np.zeros((TUNERS,n),np.float32)
    for t in range(TUNE):   # the same awake tuning as in the linked modules
        h = gain*(x@W.T)-FATIGUE*a+LEVEL*noise.standard_normal((TUNERS,n),dtype=np.float32)+1e-9
        y = np.where(h>=0,1.,-1.).astype(np.float32)
        gain = np.clip(gain*np.exp(RATE*np.sign((y!=x).mean(axis=0)-TARGET)),.01,100.).astype(np.float32)
        x,a = y,a+(y-a)/TAU
    net = Net(xi,inside,between,unit,gain,noise,rel,(BLOCK*(DAYS+NEXT)+NIGHT)//EVERY+1)
    net.run(256)
    out = {"start":net.probe()}
    for d in range(DAYS):
        net.run(BLOCK,sign=1.,tune=online)
        out[f"awake_{d+1}"] = net.probe()
    for night in NIGHTS:
        m = net.copy()
        if night=="wake":
            m.run(NIGHT,sign=1.,tune=online)
        elif night=="rest":
            m.run(NIGHT)
        elif night=="tune":
            m.run(NIGHT,links=False,tune=True)
        elif night=="unlearn":
            m.run(NIGHT,sign=-1.)
        elif night=="unlearn_cut":
            m.run(NIGHT,sign=-1.,links=False)
        elif night=="unlearn_tune":
            m.run(NIGHT,sign=-1.,links=False,tune=True)
        elif night=="scale":
            m.c *= .5
            m.run(NIGHT)
        out[f"{night}:morning"] = m.probe()
        m.run(BLOCK*NEXT,sign=1.,tune=online)
        out[f"{night}:next_day"] = m.probe()
    return out


def run(part):
    seed,rel,mode = part.split(":")
    nets = [network(float(rel),mode=="online",np.random.default_rng([20270700+int(seed),i]),
                    np.random.default_rng([20270700+int(seed),i,sum(map(ord,part))])) for i in range(NETWORKS)]
    return {k:{f:float(np.mean([x[k][f] for x in nets])) for f in nets[0][k]} for k in nets[0]}


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    cases = sorted({p.split(":",1)[1] for p in rows})
    seeds = lambda case:[rows[p] for p in rows if p.split(":",1)[1]==case]
    fields = ("modules_decided","time_near_a_pattern","switches","mean_gain","imprint_sum")
    out = {case:{moment:dict(**{f:float(np.mean([r[moment][f] for r in seeds(case)])) for f in fields},
                             per_seed=[r[moment]["modules_decided"] for r in seeds(case)]) for moment in seeds(case)[0]} for case in cases}
    rel = {case:{moment:v["modules_decided"]/max(z["start"]["modules_decided"],1e-6) for moment,v in z.items()} for case,z in out.items()}
    checks = {}
    if "0.05:plain" in rel and "0.05:online" in rel:
        r = rel["0.05:plain"]
        checks = dict(worn=r["awake_4"]<FORECAST["worn"],
                      not_restored=max(r["wake:morning"],r["rest:morning"])<FORECAST["not_restored"],
                      restored=r["unlearn:morning"]>FORECAST["restored"],
                      online_fails=rel["0.05:online"]["awake_4"]<FORECAST["online_fails"])
    return dict(sources=SOURCES,inputs=ids,key="imprint strength : gain tuning awake",result=out,relative_to_start=rel,
                forecast=FORECAST,forecast_met=checks,
                scope="Eight linked self-tuned modules of 256 units and eight patterns. Awake, every network adds its current state "
                      "to its own wiring inside each module every 64 steps, at the stated strength relative to one stored pattern. "
                      "Readings are taken on two frozen copies, 511 steps after one noise sample is reversed. Nights: wake continues "
                      "imprinting; rest stops it; tune cuts the links between modules and lets each unit adjust its gain; unlearn "
                      "subtracts the visited states; scale halves every imprint. Three seeds of two networks.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
