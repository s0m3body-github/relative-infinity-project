"""Separate irreversible spin and site records. The inverse never sets a parameter."""
from itertools import product
import sys
import unittest

import numpy as np
from rip_queue.science import evidence, verdict
from . import walk as w

s = w.s
SITES = (0,5,10,15,20,25,30,40,60,80,120,160,240)
ANGLES = tuple(range(-180,181,15))
# Clock time at the maximum reported Rabi rate, with exponential coherence
# loss as a sensitivity case. This is not a measured channel probability.
PROXY = float(-np.expm1(-(19+1.e6*.75/60000)/800))
SPIN = tuple(j/1000 for j in range(0,201,5))+(.24,.3,.4,.077,PROXY)
PANELS = ("1D","1E","1G",*s.PANELS,"4B")
OBS = {name:np.array([float(r["observed"]) for r in w.POSITIONS if r["panel"]==name])
       for name in PANELS}
WIDTH = np.array([float(r["width_steps"]) for r in w.WIDTHS])
INVERSE = ("undo/prior","undo/after","fixed/prior","fixed/after")


def bounds():
    centre = next(r for r in w.POSITIONS if r["panel"]=="4B" and int(r["site"])==0)
    upper = float(centre["observed"])+2*float(centre["se"])
    return dict(upper_two_errors=upper,union=1-12*.04,independent=.96**12,
                minimum_fault=(1-upper)/12,required_detection=upper/(1-12*.04),
                excitation_only=1-12*.03,proxy=PROXY)


def forecast(pc,ps,bias):
    # The environment learns either index or both, with independent flags.
    # An unobserved orthogonal tag removes only the corresponding coherences.
    coin = s.rotation(np.pi/4+bias)
    def start(n,initial):
        a = np.zeros((2*n+1,2),complex)
        a[n] = np.asarray(initial)/np.linalg.norm(initial)
        return np.einsum("xi,yj->xiyj",a,a.conj())
    def mask(n,spin,site):
        return ((1-site+site*np.eye(2*n+1))[:,None,:,None]*
                (1-spin+spin*np.eye(2))[None,:,None,:])
    def mix(z,a):
        return np.einsum("ia,xayb,jb->xiyj",a,z,a, optimize=True)
    def shift(z,k):
        result = np.empty_like(z)
        for i,j in product(range(2),repeat=2):
            result[:,i,:,j] = np.roll(z[:,i,:,j],(k*(1-2*i),k*(1-2*j)),axis=(0,1))
        return result
    def probs(z):
        p = s.probability(z,None)
        if abs(p.sum()-1)>1.e-11 or p.min() < -1.e-13:
            raise ValueError("invalid histogram")
        return p
    def forward(n,initial,spin=pc,site=ps):
        z = start(n,initial)
        noise = mask(n,spin,site)
        for step in range(1,n+1):
            z = shift(mix(z,coin),(-1)**(step-1))*noise
            yield step,z
    widths,panels,returns = [],{},{}
    for panel in ("1D","1G"):
        noise = (pc,ps) if panel=="1D" else (1.,1.)
        for step,z in forward(24,(1,1j),*noise):
            if step in (4,6,8,10,12,16,20,24):
                p = probs(z)
                x = np.arange(-24,25)
                widths.append(float(np.sqrt(p@((x-p@x)**2))))
            if step==6:
                panels[panel] = p[18:31:2].tolist()
                if panel=="1D":
                    state = z[12:37,:,12:37,:].copy()
                    for key,axis in s.PANELS.items():
                        panels[key] = s.probability(z,axis)[18:31:2].tolist()
    for step,z in forward(6,(0,1)):
        if step==6:
            panels["1E"] = probs(z)[::2].tolist()
    purity = float((abs(state)**2).sum())
    record = mask(12,pc,ps)
    for name in INVERSE:
        how,timing = name.split("/")
        reverse = coin.T if how=="undo" else s.rotation(-np.pi/4+bias)
        z = state.copy()
        for k in reversed(range(6)):
            if timing=="prior":
                z *= record
            z = mix(shift(z,-(-1)**k),reverse)
            if timing=="after":
                z *= record
        returns[name] = probs(z)[::2].tolist()
    # With adjoint evolution projection onto the full initial state gives
    # purity. Site detection sums this and the orthogonal initial spin.
    if returns["undo/prior"][6]+1.e-11<purity:
        raise ValueError("adjoint purity")
    return dict(pc=pc,ps=ps,bias=bias,panels=panels,widths=widths,returns=returns,purity=purity)


def score(row):
    def rms(z):
        return float(np.sqrt(np.mean(np.square(z))))
    residual = {k:v-OBS[k] for k,v in row["panels"].items()}
    error = row["widths"]-WIDTH
    returns = {name:dict(rms=rms(v-OBS["4B"]),centre=v[6],delta=v[6]-OBS["4B"][6])
               for name,v in row["returns"].items()}
    return dict(training=rms(residual["1D"]),other=rms(residual["1E"]),
                spin=rms(np.concatenate([residual[k] for k in s.PANELS])),
                random=rms(residual["1G"]),early=rms(error[:5]),late=rms(error[5:8]),
                wait=rms(error[8:]),purity=row["purity"],returns=returns)


def trial(site,mrad):
    return dict(key=[site,mrad],rows=[forecast(p,site/1000,mrad/1000) for p in SPIN])


def reduce(packets):
    todo = set(product(SITES,ANGLES))
    rows = {}
    for p,files in packets:
        a = files["tagloss.json"]
        key = p["site"],p["mrad"]
        if key not in todo or key!=tuple(a["key"]) or len(a["rows"])!=len(SPIN):
            raise ValueError("unexpected detector settings")
        todo.remove(key)
        for pc,r in zip(SPIN,a["rows"]):
            if (r["ps"],r["bias"],r["pc"])!=(key[0]/1000,key[1]/1000,pc):
                raise ValueError("wrong channel")
            rows[(*key,pc)] = r
    if todo:
        raise ValueError("incomplete")
    scores = {k:score(v) for k,v in sorted(rows.items())}
    def full(k):
        r = rows[k]
        pred = {**r["panels"],**r["returns"]}
        diff = {name:(v-OBS[name if name in OBS else "4B"]).tolist() for name,v in pred.items()}
        return dict(r,score=scores[k],residual=diff,width_error=(r["widths"]-WIDTH).tolist())
    out = {}
    for domain,condition in (("all",lambda s,a,p:True),
               ("excitation_proxy",lambda s,a,p:s<=30),
               ("nominal_coin",lambda s,a,p:a==0),
               ("spin",lambda s,a,p:s==a==0),
               ("position",lambda s,a,p:p==a==0)):
        eligible = [k for k in scores if condition(*k)]
        for target in ("training","early"):
            best = min(scores[k][target] for k in eligible)
            ties = [k for k in eligible if scores[k][target]<=best+1.e-13]
            out[domain+"/"+target] = [full(k) for k in ties]
    proxy = [full((k,0,PROXY)) for k in (0,15,30)]
    overview = [[*k,z["training"],z["early"],z["other"],z["spin"],z["late"],z["purity"],
                 *[z["returns"][name]["centre"] for name in INVERSE]] for k,z in scores.items()]
    return dict(selected=out,proxy=proxy,bounds=bounds(),observations=w.POSITIONS,widths=w.WIDTHS,
                overview=overview,columns=["site_milli","bias_mrad","spin","training","early",
                "other","spin_rms","late","purity",*INVERSE])


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes = parents("capacity-tagloss")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        from . import test_tagloss
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_tagloss)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise ValueError("detector controls")
        evidence("tagloss",trial(*map(int,sys.argv[1:])))
    verdict("diagnostic")
