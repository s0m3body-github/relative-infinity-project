"""Plan a simultaneous comparison of reflected fields, losses and readout noise."""
from functools import lru_cache
from math import sqrt
from .. import rounded as r
from . import field

PARTS=[str(i) for i in range(102)]
TAU=(1.,.9999,.999,.995,.99)
MU=(.0001,.001,.01,.05,.1)
N=tuple(range(1,9))


def design(j):
    eta,b,c,d,limit=map(float,r.DESIGNS["match" if j==101 else "plain"])
    return eta,b,c,d if j==101 else c*j/100,limit if j in (0,101) else 0.


@lru_cache(None)
def mesh(dsg):
    _,b,c,d,_=dsg
    rows=[]
    for i in range(512):
        s,t=sqrt((i+1)/256),sqrt((512-i)/256)
        x=(1-d)*s
        w=x+d
        l=max(0.,min(x,d,(4*w-3*(c*t-b*s))/5))
        y=max(0.,c*t-b*s-l)
        rows.append((l+b*t,b*s+l,(w-2*l)**2+y*y,2*(d-l)*y,
                     ((1-d)*t+d)**2+(c*s)**2,2*d*c*s))
    return rows


def limit(dsg,distance,penalty):
    _,b,c,d,old=dsg
    cut=max(z+q*(1+distance)+sqrt(x+penalty*y)+sqrt(u+penalty*v)
            for z,q,x,y,u,v in mesh(dsg))/2
    return max(old,cut,(1-c)/sqrt(2)+b+sqrt(2*c*c+2*penalty*d*c),
               sqrt(2)*b+sqrt(1+(c-b)**2+2*penalty*d*(c-b)))


@lru_cache(None)
def forecast(dsg,T,mode):
    eta,b,c,d,_=dsg
    q,shift,lo,hi=r.interval(b,c,d)
    f=sqrt(1-eta**2)
    g,pair=r.votes(5)
    v=.99
    h=eta*pair*dict(source=1.,white=v,readout=v*v)[mode]*T
    value=g*v*((1-d)*eta+T*(b+c*f))+d*h
    late=sqrt(2)*g*v*(1+f)*T
    return dict(score=value,late=late,h=h,q=q,shift=shift,lo=lo,hi=hi)


def point(dsg,cap,T,mode):
    a=forecast(dsg,T,mode)
    lo,hi,late=a["lo"],a["hi"],a["late"]
    null=(cap-lo)/(hi-lo)
    goal=(a["score"]-lo)/(hi-lo)
    tests=[r.odds.target(x,y,z) for x,y,z in
           [(null,goal,1/3),(.5,.5+late/32,2/3),(.5,.5+late/16,2/3)]]
    ns=[z["n"] if z else None for z in tests]
    return dict(**a,limit=cap,unit_gap=goal-null,counts=ns,n=max(ns) if all(ns) else None)


def best(items):
    return min((v for v in items if v is not None),default=None)


def trial(part):
    dsg=design(int(part))
    results={}
    for mu in MU:
        fields=[field.weights(n,field.odd(mu)) for n in N]
        for tag in ("coherent","tag"):
            caps=[limit(dsg,z["distance"],z["distance"] if tag=="tag" else z["penalty"])
                  for z in fields]
            for tau in TAU:
                vals=[[point(dsg,cap,tau**(n-1),m)["n"] for m in r.NOISE] for n,cap in zip(N,caps)]
                results[f"{tag}/{mu}/{tau}"]=dict(
                    source=best([x[0],n] if x[0] else None for n,x in zip(N,vals)),
                    robust=best([x[2],n] if x[2] else None for n,x in zip(N,vals)),
                    trade=best([x[0],n,*x[1:]] if x[2] and x[2]<=10**8 else None
                               for n,x in zip(N,vals)))
    return dict(design=dsg,scenarios=results)


def review(rows):
    results={}
    for k in rows["0"]["scenarios"]:
        options={p:row["scenarios"][k] for p,row in rows.items()}
        results[k]={q:best([*v[q],int(p)] if v[q] else None for p,v in options.items())
                    for q in ("source","robust","trade")}
        results[k].update(plain=options["0"],match=options["101"])
    return dict(flags=[],scenarios=results)
