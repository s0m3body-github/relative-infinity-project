"""Exact number of fully trained wrong signs before drawing a deployment subset."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb
from . import odds, latch as l
from .. import learn, independent

PARTS=[str(i) for i in range(33)]
E=F(1,8)


@lru_cache(None)
def hyper(n,s,b):
    return [F(comb(s,j)*comb(n-s,b-j),comb(n,b)) for j in range(b+1)]


def vote(n,s,r):
    return sum(hyper(n,s,r)[r//2+1:])


def after(n,s,b,active):
    # Number of currently wrong marks selected. The new burst may still fail.
    if not active:
        return hyper(n,s,b)
    out=[F(0)]*(b+1)
    for i,p in enumerate(learn.binomial(s,1-E)):
        for j,q in enumerate(learn.binomial(n-s,E)):
            d=i+j
            start=0 if b<=d else i
            group=hyper(d,i,b) if b<=d else hyper(n-d,s-i,b-d)
            for k,v in enumerate(group):
                out[start+k]+=p*q*v
    if sum(out)!=1:
        raise ArithmeticError("selection")
    return out


def enumerate_five(s,b):
    n=5
    out=[F(0)]*(b+1)
    for screen in product((0,1),repeat=n):
        p=F(1)
        for i,v in enumerate(screen):
            p*=1-E if (i<s)==bool(v) else E
        groups=[z for z in combinations(range(n),b) if sum(screen[i] for i in z)==min(sum(screen),b)]
        for z in groups:
            out[sum(i<s for i in z)]+=p/len(groups)
    return out


def trial(part):
    s=int(part)
    return {key:list(map(str,after(32,s,8,active))) for key,active in (("chosen",True),("blind",False))}


def distribution(rows,k,key):
    old=independent.majority(9,E)
    before=[F(0)]*33
    for i,p in enumerate(learn.binomial(k,1-old)):
        for j,q in enumerate(learn.binomial(32-k,old)):
            before[i+j]+=p*q
    missed=[F(0)]*25
    for s,w in enumerate(before):
        for r,v in enumerate(rows[str(s)][key]):
            if F(v):
                missed[s-r]+=w*F(v)
    out=[F(0)]*33
    for i,p in enumerate(missed):
        for j,q in enumerate(learn.binomial(8,independent.majority(5,E))):
            out[i+j]+=p*q
    if sum(out)!=1 or min(out)<0:
        raise ArithmeticError("distribution")
    return out


def design(risk,wire=0.,common=0.,vis=1.,allow=0.):
    g=vis*float(1-2*risk)*(1-2*common)
    w,eta,bound=odds.device("joint")
    a=g*l.B*eta
    f=(1-eta**2)**.5
    b=g*l.B*(1+f)/2
    keep,overwrite,write=b*(1-wire),b/2,g*l.B*(eta+f)*(1-wire)/2
    mean=w*a+(1-w)*keep
    goals=[.5+mean/8,.5+(keep-overwrite)/16,.5+(keep-write)/16]
    streams=[odds.target(x+allow,y,p) for x,y,p in zip([.5+bound/8,.5,.5],goals,[1/3,2/3,2/3])]
    n=max(r["n"] for r in streams) if all(streams) else None
    return dict(mean=mean,gap=mean-bound,n=n,share=max(0.,(mean-bound)/(l.bounds(w)["kept"]-bound)),
                critical_visibility=bound/mean if mean>0 else None,
                critical_inversion=(1-bound/mean)/2 if mean>bound else None)


def evaluate(rows,k,key):
    dist=distribution(rows,k,key)
    risk=sum(i*p for i,p in enumerate(dist))/32
    if risk!=learn.predict(32,k,8)["active" if key=="chosen" else "borrow"]:
        raise ArithmeticError("single delivery")
    table=[]
    for r in range(1,32,2):
        bad=sum(w*vote(32,i,r) for i,w in enumerate(dist))
        table.append(dict(links=r,risk=float(bad),independent=float(learn.error(r,risk)),**design(bad)))
    controls={}
    for r in (1,3,5,7):
        bad=sum(w*vote(32,i,r) for i,w in enumerate(dist))
        controls[str(r)]=dict(mark=design(bad,wire=.01),common=design(bad,common=.005),
                              visible=design(bad,vis=.99),allowance=design(bad,allow=.001))
    return dict(distribution=[float(w) for w in dist],table=table,controls=controls)


def review(rows):
    results={name:{str(k):evaluate(rows,k,name) for k in learn.K} for name in ("chosen","blind")}
    spans={name:{k:[v["links"] for v in group["table"] if v["n"]] for k,group in cases.items()}
           for name,cases in results.items()}
    return dict(flags=[],passing=spans,results=results)


if __name__=="__main__":
    print(review({p:trial(p) for p in PARTS})["passing"])
