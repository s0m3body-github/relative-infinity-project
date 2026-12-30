"""Rational bounds and conditional budgets on all heralds."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import sqrt,isqrt
from pathlib import Path
import json
from ... import delivery,odds
from ..circle import same

PARTS=[str(i) for i in range(128)]
DESIGNS={"match":tuple(map(F,("0.8201","0.184","0.697650877","0.697650877","1.38442046"))),
         "plain":tuple(map(F,("0.8212","0.206","0.694776480","0","1.40438796")))}
NOISE=("source","white","readout")
WIDTH=(1,3,5,7)
SCALE=10**22


def up(q):
    return F(isqrt(int(q*SCALE*SCALE))+1,SCALE)


def caps(name):
    _,b,c,d,_=DESIGNS[name]
    assert 0<=d<=c<=1 and 0<=b<=c
    return (up(F(1,2))*(1+c)+b,up(1+(c-b)**2)+up(F(2))*b)


def bound(name,i):
    # Round both distant coordinates up independently. Use a valid
    # triangle multiplier at those two rational endpoints.
    _,b,c,d,_=DESIGNS[name]
    out=F(0)
    for j in range(64*i,64*i+64):
        s,t=up(F(j+1,4096)),up(F(8192-j,4096))
        x=(1-d)*s
        w=x+d
        y=c*t-b*s
        l=max(F(0),min(x,d,(4*w-3*y)/5))
        cut=2*l+b*s+up((w-2*l)**2+max(F(0),y-l)**2)
        other=b*t+up(((1-d)*t+d)**2+(c*s)**2)
        out=max(out,(cut+other)/2)
    return out


@lru_cache(None)
def votes(width):
    data=json.loads((Path(__file__).parents[2]/"delivery.json").read_text())
    rows={p:data["results"][p]["data"] for p in delivery.PARTS}
    dist=delivery.distribution(rows,4,"chosen")
    mean=[1-2*delivery.vote(32,i,width) for i in range(33)]
    first=sum(p*m for p,m in zip(dist,mean))
    pair=sum(p*m*m for p,m in zip(dist,mean))
    old=data["audit"]["results"]["chosen"]["4"]["table"][width//2]["risk"]
    same(float((1-first)/2),old)
    assert pair>=first**2
    return float(first),float(pair)


def interval(b,c,d):
    # Add opposite constants on equally likely groups to center their
    # outcome ranges at a common value. The late input is still uniform.
    t=sqrt(2)
    a=1-d
    q=min(2*a,max(0.,a+c-max(b,d/t)))
    match=[t*(q*i+2*b*j)+2*d*i*j for i,j in product((-1,1),repeat=2)]
    opposite=[t*((2*a-q)*i+2*c*j) for i,j in product((-1,1),repeat=2)]
    shift=(max(match)+min(match))/4
    ys=[u-shift for u in match]+[u+shift for u in opposite]
    return q,shift,min(ys),max(ys)


def profile(name,width,v,noise,wire=0.,allow=0.):
    eta,b,c,d,limit=map(float,DESIGNS[name])
    q,shift,lo,hi=interval(b,c,d)
    f=sqrt(1-eta**2)
    g,pair=votes(width)
    h=eta*pair*dict(source=1.,white=v,readout=v*v)[noise]
    # The independent signs of the two axes kill all wrong-axis terms.
    value=(1-d)*g*v*eta+(1-wire)*(g*v*(b+c*f)+d*h)
    late=sqrt(2)*g*v*(1+f)
    keep=late*(1-wire)
    base=[(limit-lo)/(hi-lo),.5,.5]
    goals=[(value-lo)/(hi-lo),.5+(keep-late/2)/16,.5+keep/16]
    tests=[odds.target(x+allow,y,p) for x,y,p in zip(base,goals,[1/3,2/3,2/3])]
    counts=[z["n"] if z else None for z in tests]
    return dict(limit=limit,score=value,late=keep,h=h*(1-wire),q=q,shift=shift,
                lo=lo,hi=hi,unit_gap=goals[0]-base[0]-allow,counts=counts,
                n=max(counts) if all(counts) else None)


def trial(part):
    j=int(part)
    width=WIDTH[j%4]
    v=1-(j//4)*.001
    out=dict(visibility=v,links=width)
    for name in DESIGNS:
        y=bound(name,j)
        assert y<DESIGNS[name][-1] and max(caps(name))<DESIGNS[name][-1]
        out[name]=dict(bound=str(y),trials={mode:profile(name,width,v,mode)["n"] for mode in NOISE})
    return out


def review(rows):
    results={}
    for name in DESIGNS:
        top=max(F(v[name]["bound"]) for v in rows.values())
        scans={str(w):{mode:min((v["visibility"] for v in rows.values()
                                if v["links"]==w and v[name]["trials"][mode]),default=None)
                       for mode in NOISE} for w in WIDTH}
        costs={str(w):{str(v):{mode:profile(name,w,v,mode)["n"] for mode in NOISE}
                       for v in (1.,.99,.985,.98)} for w in WIDTH}
        for v in rows.values():
            if v["visibility"] in (1.,.99,.985,.98):
                same(v[name]["trials"],costs[str(v["links"])][str(v["visibility"])])
        results[name]=dict(upper=list(map(float,caps(name)))+[float(top)],max_rational=str(top),
                           design=list(map(float,DESIGNS[name])),sufficient=scans,costs=costs,
                           example=profile(name,5,.99,"source"),
                           wire=profile(name,5,.99,"source",wire=.01),
                           allowance=profile(name,5,.99,"source",allow=.001))
    return dict(flags=[],results=results,deliveries={str(w):votes(w) for w in WIDTH})
