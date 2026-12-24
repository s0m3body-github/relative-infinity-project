"""What can be seen with repeated spin readouts and a local loop of contacts?"""
from itertools import product
import json
import numpy as np
from .tasks import COST

SIGNS = (-1,1)
LAWS = ("replace","retain","close")
N = 2**20
PRIMARY = "X/3/positive/half/strong"


def pattern(h,record,p,a):
    # Summing the fair intermediate signs leaves only the product around the closed loop.
    b = np.asarray(record)
    return float(np.prod(.5+b*(p-.5))+h*np.prod(a*b))


def history(h,rho,law):
    for j,k in product(SIGNS,repeat=2):
        if law=="retain":
            prob = (1+h*j*rho)*(1+j*k*rho)/4
        elif law=="close":
            prob = (1+h*j*k*rho)/4
        elif law=="replace":
            prob = .25
        else:
            raise ValueError(law)
        yield j,k,prob


def exact(v,n,p,a,rho,law):
    if abs(a)>min(p,1.-p) or max(abs(v),abs(rho))>1:
        raise ValueError("invalid physical reading")
    # r[0] is the response to the new choice. Later settings are fixed at +1.
    spins = np.array(list(product(SIGNS,repeat=3)))
    probes = np.array(list(product(SIGNS,repeat=n)))
    bare = np.prod(.5+probes*(p-.5),axis=1)
    correction = np.prod(probes*a,axis=1)
    delta = np.zeros((len(spins),len(probes)))
    for x in SIGNS:
        pmf = np.zeros_like(delta)
        for h in SIGNS:
            signal = np.zeros(len(spins))
            for j,k,w in history(h,rho,law):
                signal += .5*w*np.prod((1+spins*v*np.array([x*h,j,k]))/2,axis=1)
            pmf += np.outer(signal,bare+h*correction)
        if abs(pmf.sum()-1.)>1.e-11 or pmf.min() < -1.e-14:
            raise ArithmeticError("probability mass")
        delta += x*pmf
    # Positive-product contrast for x=+ vs x=-. Integrate every other record.
    first,second,third = spins.T
    simple = lambda sign:float(delta[sign==1].sum())
    parity = np.prod(probes,axis=1)
    return dict(tv=float(abs(delta).sum()/2),spin=simple(first),
                pair=simple(first*second),triple=simple(first*second*third),
                ordered=float(delta[np.outer(first,parity)==1].sum()),
                missing=float(abs(delta.reshape(len(spins),-1,2).sum(axis=-1)).sum()/2))


def simulate(v,n,p,a,rho,seed):
    rng = np.random.default_rng(51511+seed)
    def sign(q=.5):
        return 2*(rng.random(N)<q).astype(np.int8)-1
    x,h,j,k = (sign() for _ in range(4))
    eta,other = sign((1+rho)/2),sign((1+rho)/2)
    s,t,u = (sign((1+v)/2) for _ in range(3))
    r = x*h*s
    # Adjacent contacts use the entering and leaving orientation of a local branch.
    start = sign()
    prev = start
    result = np.ones(N,dtype=np.int8)
    for i in range(n):
        nxt = sign() if i<n-1 else h*start
        result *= sign(p+a*prev*nxt)
        prev = nxt
    rows = {}
    for law,(a2,a3) in dict(replace=(j,k),retain=(h*eta,h*eta*other),close=(j,h*j*eta)).items():
        rows[law] = dict(spin=np.mean(x*r),pair=np.mean(x*r*a2*t),
                         triple=np.mean(x*r*a2*t*a3*u),ordered=np.mean(x*r*result))
    return rows


def run(axis,order,coupling,bias,memory,seed):
    joint = json.loads((COST/"joint.json").read_text())
    v = 2*joint["joint"]["optical/shuffle/isotropic"]["predictions"]["pooled"][axis]["predicted"]-1
    n = int(order)
    p = {"half":.5,"biased":.42}[bias]
    a = {"positive":.4,"negative":-.4,"weak":.15,"silent":0.}[coupling]
    rho = {"strong":1.,"partial":.3,"reverse":-.75}[memory]
    obs = simulate(v,n,p,a,rho,int(seed))
    expected = {law:exact(v,n,p,a,rho,law) for law in LAWS}
    return dict(sample=obs,expected=expected,visibility=v,count=N)


def reduce(rows):
    out,flags = {},[]
    for key in sorted({k.rsplit("/",1)[0] for k in rows}):
        matched = [row for name,row in rows.items() if name.startswith(key+"/")]
        n = sum(row["count"] for row in matched)
        out[key] = {}
        for law,target in matched[0]["expected"].items():
            avg = {}
            for field in matched[0]["sample"][law]:
                avg[field] = float(np.mean([row["sample"][law][field] for row in matched]))
                if abs(avg[field]-target[field])>6/np.sqrt(n):
                    flags.append([key,law,field])
            out[key][law] = dict(target=target,mean=avg,trials=n)
    return dict(primary=out[PRIMARY],cases=out,flags=flags)
