"""A four-term bound after a hidden signed exchange of the two axes."""
from functools import lru_cache
from math import hypot,sqrt
from ..circle import C,T,END,r

PARTS=[str(i) for i in range(101)]
LOSSES=("source","white","readout")


@lru_cache(None)
def balance(b):
    def sides(c):
        mu=min(b,c-C/END)
        return r*(1+c)+b,hypot(1.,c-mu)+(b-mu)+T*mu,mu
    lo,hi=.55,.78
    for _ in range(52):
        c=(lo+hi)/2
        a,e,mu=sides(c)
        if a<e:
            lo=c
        else:
            hi=c
    return c,*sides(c)


def detour(b,c,d,sl,sh,tl,th):
    # s and t are lengths of the two distant axes after normalization.
    # H <= 1 or H <= 1-|K|+|M|. Use the stronger bound on each interval.
    x=(1-d)*sh
    y=c*th-b*sl
    cap=b*sh+d+min(hypot(x,max(0.,y)),
                   d+hypot(max(0.,x-d),max(0.,y-d)))
    other=b*th+hypot((1-d)*th+d,c*sh)
    return (cap+other)/2


def product(b,c,d,n):
    upper=sample=0.
    sl,th=0.,T
    for j in range(1,n+1):
        sh,tl=sqrt(2*j/n),sqrt(2*(n-j)/n)
        upper=max(upper,detour(b,c,d,sl,sh,tl,th))
        sample=max(sample,detour(b,c,d,sh,sh,tl,tl))
        sl,th=sh,tl
    return upper,sample


def loss(eta,b,c,d,limit):
    base=(1-d)*eta+b+c*sqrt(1-eta**2)
    return dict(ideal=base+d*eta,source=(limit-d*eta)/base,white=limit/(base+d*eta),
                readout=2*limit/(base+sqrt(base**2+4*d*eta*limit)))


def evaluate(b,d,n):
    c,e,f,mu=balance(b)
    assert 0<=d<=c<=1 and 0<=mu<=b and abs(e-f)<1e-12
    a,sample=product(b,c,d,n)
    eta=1/hypot(1.,c)
    limit=max(e,f,a)
    return dict(b=b,c=c,d=d,eta=eta,first=e,second=f,caps=max(e,f),mu=mu,
                product=a,sample=sample,limit=limit,**loss(eta,b,c,d,limit))


def trial(part):
    b=.16+.002*int(part)
    z=[evaluate(b,j/100,512) for j in range(69)]
    return dict(zero=z[0],source=min(z,key=lambda x:x["source"]),
                readout=min(z,key=lambda x:x["readout"]),
                thresholds=[[x[k] for k in (*LOSSES,"product")] for x in z])


def review(rows):
    a=min((v["source"] for v in rows.values()),key=lambda z:z["source"])
    b=min((v["zero"] for v in rows.values()),key=lambda z:z["readout"])
    return dict(flags=[],source=a,other=b,
                refinement=[evaluate(a["b"],a["d"],n) for n in (2048,8192,32768)],
                reference=evaluate(.24,.25,8192),settings=len(rows)*69)
