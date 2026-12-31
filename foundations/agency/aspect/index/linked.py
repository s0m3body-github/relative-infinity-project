"""Does one open outcome decide the content held in many self-tuned modules, and does that grow with their number?"""
import json
from math import pi,sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-linked-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"linked.py":sha(HERE/"linked.py")}
UNITS,STORED,K,TAU,FATIGUE,LEVEL,SHARE,TARGET = 256,8,8,16,1.,1.,.5,.16
TUNE,RATE,TUNERS,BURN,WINDOW,TRIALS,NETWORKS,SEED,LATE = 3000,.02,24,256,1024,96,2,20270115,64
LAGS,NEAR = (128,511,1023),.5
COUNTS,LINKS,PAIRINGS = (1,2,4,8,16),("0","0.1","0.3","1"),("same","shuffled")
BETWEEN,DENSITY = 1.,1.   # DENSITY: share of ordered module pairs that are linked
APART = 0.   # share of modules cut from all others after the awake tuning: the last ones, or the first (with the origin) if negative
INPUT,DREAM,BLOCK = (0.,0.),False,128   # share of modules (the last ones) given an outside pattern, and its strength; DREAM removes it after tuning
STATES = {"awake":(1.,1.,0.),"sedated":(.5,1.,0.),"noiseless":(1.,0.,0.),"seizure":(1.,1.,3.)}


def network(state,count,link,pairing,rng,noise):
    factor,keep,drive = STATES[state]
    n = UNITS*count
    xi = rng.choice((-1.,1.),size=(count,STORED,UNITS)).astype(np.float32)
    W = np.zeros((n,n),np.float32)
    scale = sqrt(UNITS/STORED)/UNITS
    for a in range(count):
        A = slice(a*UNITS,(a+1)*UNITS)
        H = xi[a].T@xi[a]*scale
        np.fill_diagonal(H,0)
        R = np.zeros((UNITS,UNITS),np.float32)
        for i in range(UNITS):
            R[i,rng.choice(UNITS,K,replace=False)] = rng.normal(size=K)/sqrt(K)
        W[A,A] = SHARE*H+(1-SHARE)*R
        sources = [b for b in range(count) if b!=a and (DENSITY>=1 or rng.random()<DENSITY)]
        for b in sources:
            if link:
                # Pattern k here is associated with pattern k there, or with a different one for every pair of modules.
                order = np.arange(STORED) if pairing=="same" else rng.permutation(STORED)
                W[A,b*UNITS:(b+1)*UNITS] = link*SHARE*scale/len(sources)*(xi[a].T@xi[b][order])
    gain = np.ones(n,np.float32)
    fed = range(count-round(INPUT[0]*count),count)
    def outside(rows,pick):   # one stored pattern shown to each fed module; a new one every BLOCK steps
        e = np.zeros((rows,n),np.float32)
        for j,m in enumerate(fed):
            e[:,m*UNITS:(m+1)*UNITS] = INPUT[1]*xi[m][pick[:,j]]
        return e
    def step(x,a,z,t,factor=1.,level=LEVEL,drive=0.,ext=0.):
        h = factor*(gain*(x@W.T)-FATIGUE*a)+ext+level*z+drive*np.sin(2*pi*t/8)+1e-9
        x = np.where(h>=0,1.,-1.).astype(np.float32)
        return x,a+(x-a)/TAU
    draw = lambda m:noise.standard_normal((m,n),dtype=np.float32)
    # Awake tuning: each unit moves its own input gain from its own flip rate. The gains are then frozen for every state.
    x,a = noise.choice((-1.,1.),size=(TUNERS,n)).astype(np.float32),np.zeros((TUNERS,n),np.float32)
    ext = 0.
    for t in range(TUNE):
        if len(fed) and t%BLOCK==0:
            ext = outside(TUNERS,noise.integers(STORED,size=(TUNERS,len(fed))))
        y,a = step(x,a,draw(TUNERS),t,ext=ext)
        gain *= np.exp(RATE*np.sign((y!=x).mean(axis=0)-TARGET)).astype(np.float32)
        gain = np.clip(gain,.01,100.)
        x = y
    if BETWEEN!=1:   # links between modules weakened after the awake tuning, as in a disconnection
        inside = np.kron(np.eye(count,dtype=np.float32),np.ones((UNITS,UNITS),np.float32))
        W = W*inside+BETWEEN*W*(1-inside)
    if APART:
        cut = round(abs(APART)*count)
        gone = np.arange(count)<cut if APART<0 else np.arange(count)>=count-cut
        inside = np.kron(np.eye(count,dtype=np.float32),np.ones((UNITS,UNITS),np.float32))
        stay = np.repeat(~gone,UNITS).astype(np.float32)
        W = W*inside+W*(1-inside)*stay[:,None]*stay[None,:]
        del inside
    shown = [0.]
    def go(x,a,z,t):
        return step(x,a,z,t,factor,LEVEL*keep,drive,shown[0])
    def show(t):
        if len(fed) and not DREAM and t%BLOCK==0:
            shown[0] = outside(TRIALS,noise.integers(STORED,size=(TRIALS,len(fed))))
    def held(x):
        o = np.einsum("tmu,mpu->tmp",x.reshape(len(x),count,UNITS),xi)/UNITS
        return np.abs(o).argmax(axis=2),np.abs(o).max(axis=2)>NEAR
    xa,aa = noise.choice((-1.,1.),size=(TRIALS,n)).astype(np.float32),np.zeros((TRIALS,n),np.float32)
    for t in range(BURN):
        show(t)
        xa,aa = go(xa,aa,draw(TRIALS),t)
    xb,ab,rows,site = xa.copy(),aa.copy(),np.arange(TRIALS),noise.integers(UNITS,size=TRIALS)   # the reversed outcome is in module 0
    count_ret,near,switches,last = np.zeros(TRIALS),0.,np.zeros(TRIALS),held(xa)[0][:,0]
    total,origin,elsewhere,joint,free,follow = {},{},{},{},{},{}
    for t in range(WINDOW):
        show(BURN+t)
        za = draw(TRIALS)
        zb = za.copy()
        if t==0:
            zb[rows,site] *= -1
        xa,aa = go(xa,aa,za,BURN+t)
        xb,ab = go(xb,ab,zb,BURN+t)
        ia,na = held(xa)
        near += float(na.mean())/WINDOW
        switches += na[:,0]&(ia[:,0]!=last)
        last = np.where(na[:,0],ia[:,0],last)
        if t>LATE:
            count_ret += (xa!=xb)[rows,site]
        if t in LAGS:
            ib,nb = held(xb)
            differ = na&nb&(ia!=ib)
            total[t] = float(differ.sum(axis=1).mean())
            origin[t] = float(differ[:,0].mean())
            elsewhere[t] = float(differ[:,1:].mean()) if count>1 else 0.
            joint[t] = float((differ.sum(axis=1)>count/2).mean())
            free[t] = float(differ[:,:count-len(fed)].sum(axis=1).mean())
            hit = differ[:,0]
            follow[t] = float(differ[hit,1:].mean()) if count>1 and hit.any() else 0.
    return dict(modules_decided=float(np.mean(list(total.values()))),modules_decided_late=total[LAGS[-1]],
                origin_decided_late=origin[LAGS[-1]],other_module_decided_late=elsewhere[LAGS[-1]],most_modules_decided_late=joint[LAGS[-1]],
                unfed_modules_decided_late=free[LAGS[-1]],others_decided_when_origin_is_late=follow[LAGS[-1]],
                late_return_count=float(count_ret.mean()),time_near_a_pattern=near,switches=float(switches.mean()),
                mean_gain=float(gain.mean()),units=float(n))


def run(part):
    state,count,link,pairing = part.split(":")
    nets = [network(state,int(count),float(link),pairing,np.random.default_rng([SEED,i,int(count)]),
                    np.random.default_rng([SEED,i,sum(map(ord,part))])) for i in range(NETWORKS)]
    return {k:float(np.mean([x[k] for x in nets])) for k in nets[0]}


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    table = {s:{f"{l}:{p}":{str(c):rows[f"{s}:{c}:{l}:{p}"] for c in COUNTS} for l in LINKS for p in PAIRINGS} for s in STATES}
    x = np.log(COUNTS[1:])
    growth = {k:float(np.polyfit(x,np.log([max(z[str(c)]["modules_decided_late"],1e-4) for c in COUNTS[1:]]),1)[0])
              for k,z in table["awake"].items()}
    return dict(sources=SOURCES,inputs=ids,key="link between modules : pairing of patterns",by_state=table,
                exponent_of_modules_decided_with_count=growth,
                scope="Modules of 256 units with eight stored patterns each, fatigue 1, noise 1, gains tuned awake by each unit from its "
                      "own flip rate and then frozen. One noise sample is reversed in module 0. Modules decided: the number of modules "
                      "in which both copies are near a stored pattern and the patterns differ. Exponent 1 means the reading grows in "
                      "proportion to the number of modules; 0 means it does not grow.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
