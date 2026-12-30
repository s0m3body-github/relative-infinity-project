"""One-sided enclosures for the three failure classes with a private exchange."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil,comb
from .. import rounded as r
from . import survey as s

PARTS=r.PARTS


def upward(x,scale=10**18):
    return F(ceil(x*scale),scale)


def weights(mu,n):
    assert 0<=mu<=F(1,4) and n>=1
    # Alternating bounds on half of 1-exp(-2 mu).
    term=F(1)
    lo=F(0)
    for k in range(1,17):
        term*=-2*mu/k
        lo-=term/2
    hi=lo-term/2*(-2*mu/17)
    assert 0<=lo<=hi<=F(1,2)
    a=[hi**k*(1-lo)**(n-k) for k in range(n+1)]
    D=L=F(0)
    for j in range(n):
        x,y=a[j],a[n-j]
        if x*y:
            D+=2*comb(n-1,j)*r.up(x*y)
            L+=4*comb(n-1,j)*x*y/(x+y)
    return upward(D),upward(L)


@lru_cache(None)
def specs():
    items={}
    for mu in ("0.01","0.05"):
        for n in range(1,9):
            D,L=weights(F(mu),n)
            for j in (0,100,101):
                items[f"pure/{j}/{mu}/{n}"]=(j,D,L)
            if mu=="0.01":
                items[f"tag/100/{mu}/{n}"]=(100,D,D)
    for j,mu,n in [(35,"0.01",5),(30,"0.001",1)]:
        items[f"pure/{j}/{mu}/{n}"]=(j,*weights(F(mu),n))
    for distance in ("0.00","0.20","0.22","0.24","0.26","0.28","0.30"):
        items["independent/0/"+distance]=(0,F(distance),F(distance))
    items["independent/101/0.00"]=(101,F(0),F(0))
    return items


def coeffs(j):
    eta,b,c,d,limit=r.DESIGNS["match" if j==101 else "plain"]
    return b,c,d if j==101 else c*j/100,limit if j in (0,101) else F(0)


def caps(j,L):
    b,c,d,_=coeffs(j)
    return ((1-c)*r.up(F(1,2))+b+r.up(2*c*c+2*L*d*c),
            b*r.up(F(2))+r.up(1+(c-b)**2+2*L*d*(c-b)))


def cells(j,i):
    b,c,d,_=coeffs(j)
    for h in range(64*i,64*i+64):
        s,t=r.up(F(h+1,4096)),r.up(F(8192-h,4096))
        x=(1-d)*s
        w=x+d
        l=max(F(0),min(x,d,(4*w-3*(c*t-b*s))/5))
        y=max(F(0),c*t-b*s-l)
        yield (l+b*t,b*s+l,(w-2*l)**2+y*y,2*(d-l)*y,
               ((1-d)*t+d)**2+(c*s)**2,2*d*c*s)


def product(a,b,x,y,z,w,D,L):
    return (a+b*(1+D)+r.up(x+y*L)+r.up(z+w*L))/2


def trial(part):
    grid={j:list(cells(j,int(part))) for j in {v[0] for v in specs().values()}}
    return {name:str(upward(max(product(*cell,D,L) for cell in grid[j])))
            for name,(j,D,L) in specs().items()}


def review(rows):
    results={}
    for name,(j,D,L) in specs().items():
        bounds=[*caps(j,L),max(F(v[name]) for v in rows.values())]
        previous=coeffs(j)[-1]
        cap=upward(max(previous,*bounds),10**8)
        if name.endswith("/0.00"):
            assert cap==previous
        n=1 if name.startswith("independent") else int(name.split("/")[-1])
        budgets={str(tau):[s.point(s.design(j),float(cap),tau**(n-1),m)["n"] for m in r.NOISE]
                 for tau in s.TAU}
        results[name]=dict(distance=str(D),penalty=str(L),upper=list(map(float,bounds)),
                           rational=list(map(str,bounds)),limit=float(cap),n=budgets)
    trade={}
    for name,tau in [("pure/35/0.01/5",.9999),("pure/30/0.001/1",1.),
                     ("pure/100/0.01/3",.999),("pure/0/0.01/1",1.)]:
        j,_,_=specs()[name]
        n=int(name.split("/")[-1])
        trade[name]={m:s.point(s.design(j),results[name]["limit"],tau**(n-1),m) for m in r.NOISE}
        assert [p["n"] for p in trade[name].values()]==results[name]["n"][str(tau)]
    return dict(flags=[],results=results,examples=trade)
