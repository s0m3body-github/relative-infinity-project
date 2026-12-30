"""Repeat the full record, certify a rounded score and compare like costs."""
import json
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt,sqrt
from pathlib import Path
from .. import odds,review as prior
from . import circle,plane,cells,optics,source,box,chart
from .circle import same

HERE=Path(__file__).parent
STUDIES=dict(circle=circle,plane=plane,cells=cells,optics=optics,source=source,box=box)
PARTS=[str(i) for i in range(129)]
B,C=F("0.302291732"),F("0.693334386")
ETA=.8218
LIMIT=1.499659960


def lower(v):
    m=10**30
    return F(isqrt(int(v*m*m)),m)


def upper(v):
    return lower(v)+F(1,10**30)


def algebra():
    # c-b is below the slope at o=sqrt(2)-1. Bound the writer by
    # sqrt(x) <= (s+x/s)/2 at a fixed positive rational s per term.
    r=upper(F(1,2))
    t=F("0.600726336")
    end=upper(1-(lower(2)-1)**2)
    assert 0<C-B<(lower(2)-1)/end and C<1
    terms=(((1+B)**2,C*C),(0,B*B),(C*C,1))
    def tangent(z):
        value=0
        for l,h in terms:
            s=lower(t*l+(1-t)*h)
            value+=(s+(z*l+(1-z)*h)/s)/2
        return r*value
    score=[r*(1+C)+B,end+B+(upper(2)-1)*C,max(tangent(0),tangent(1))]
    assert max(score)<F("1.499659960")
    ideal=ETA+float(B)+float(C)*sqrt(1-ETA**2)
    return dict(upper=list(map(float,score)),ideal=ideal,critical=LIMIT/ideal,
                weights=[1.,float(B),float(C)],eta=ETA,limit=LIMIT)


def forecast(risk,vis,wide=False,wire=0.,allow=0.):
    b,c=float(B),float(C)
    scale=sqrt(2)*(1+2*c if wide else 1+b+c)
    g=vis*(1-2*risk)
    f=sqrt(1-ETA**2)
    value=g*(ETA+(1-wire)*(b+c*f))
    late=g*sqrt(2)*(1+f)
    keep=late*(1-wire)
    write=g*sqrt(2)*(ETA+f)*(1-wire)
    goals=[.5+value/(2*scale),.5+(keep-late/2)/16,.5+(keep-write)/16]
    base=[.5+LIMIT/(2*scale),.5,.5]
    streams=[odds.target(x+allow,y,p) for x,y,p in zip(base,goals,[1/3,2/3,2/3])]
    counts=[v["n"] if v else None for v in streams]
    for match,i,j in product((False,True),(-1,1),(-1,1)):
        a=1 if wide else 1+(c-b)*(1 if match else -1)
        u=sqrt(2)*(i*a+2*j*(b if match else c))
        assert abs(u)<=scale+1e-14
    return dict(mean=value,range=scale,streams=counts,n=max(counts) if all(counts) else None)


def transfer():
    rows=prior.archive("delivery")["audit"]["results"]["chosen"]["4"]
    result={}
    for row in rows["table"][:4]:
        risk=row["risk"]
        lid=str(row["links"])
        result[lid]=dict(risk=risk,earlier=row["n"],earlier99=rows["controls"][lid]["visible"]["n"],
                      clean=forecast(risk,1.),visible=forecast(risk,.99),
                      wide=forecast(risk,.99,True),wire=forecast(risk,.99,wire=.01),
                      allowance=forecast(risk,.99,allow=.001))
    return result


@lru_cache(None)
def archive(name):
    return json.loads((HERE/(name+".json")).read_text())


def independent(j):
    from math import cos,sin,pi
    m1,m2,alpha,beta,t2,t3,tx=shift=source.shifts(j)
    mu=(.34+m1,.19+m2,0.)
    def turn(v,a):
        x,y=v
        return (x*cos(a)-y*sin(a),x*sin(a)+y*cos(a))
    def moments(v):
        x,y=v
        return (x*x+y*y,x*x-y*y,2*x*y)
    err=0.
    for path in optics.DATA:
        h=path if path!="start" else ""
        raw=source.filters(path,shift)
        for l,r in product(((1.,0.),(0.,1.),(sqrt(.5),sqrt(.5))),repeat=2):
            u,v=l,r
            for i in range(0,len(h),2):
                sign=1 if h[i+1]=="+" else -1
                angle=(pi/4 if h[i]=="X" else 0.)+(0. if sign>0 else pi/2)
                x,y=turn(u,-angle)
                f=mu[i//2]
                u=turn((x*cos(f),y*sin(f)),angle)
                row=optics.DATA[h[:i+2]]
                e=sign if i==2 and h[i]=="X" else 0
                u=turn(u,-row["alpha"]-e*alpha)
                v=turn(v,-row["beta"]-e*beta)
            p,z,x=moments(u)
            _,a,b=moments(v)
            k=len(h)//2
            t=optics.DATA[path]["theta"]+(0.,t2,tx if h[2:3]=="X" else t3)[k]
            values=dict(prob=p,W=p-z*a-x*b,S=2*cos(2*mu[k])*(sin(t)*z*a+cos(t)*x*b))
            state=[c*d for c,d in product(moments(l),moments(r))]
            for key,actual in values.items():
                err=max(err,abs(source.dot(raw[key],state)-actual))
    if err>1e-10:
        raise ArithmeticError(err)
    return err


def trial(part):
    j=int(part)
    old=prior.trial(prior.PARTS[j]) if j<len(prior.PARTS) else {}
    names=[]
    for name,m in STUDIES.items():
        if j>=len(m.PARTS):
            continue
        row=archive(name)["results"][part]
        same(row,dict(data=m.trial(part),flags=[]))
        if name=="source":
            for key,cal in (("fixed",True),("free",False)):
                lines=source.constraints(source.shifts(j),2.,cal)
                same(row["data"][key],source.verify(lines,row["data"][key]["weights"]))
        names.append(name)
    return dict(old=old,names=names,independent=independent(j))


def review(rows):
    old=prior.review({p:rows[str(i)]["old"] for i,p in enumerate(prior.PARTS)})
    if old.pop("chart")!=(HERE.parent/"comparison.svg").read_text():
        raise ValueError("original optical comparison changed")
    same(old,json.loads((HERE.parent/"review.json").read_text()))
    counts={}
    for name,m in STUDIES.items():
        z=archive(name)
        parts={p for p,v in rows.items() if name in v["names"]}
        assert parts==set(m.PARTS)==set(z["results"])-{"tests"}
        same(z["flags"],{})
        same(z["audit"],m.review({p:z["results"][p]["data"] for p in m.PARTS}))
        counts[name]=len(parts)
    picture=chart.plot(archive("plane"),archive("cells"))
    return dict(flags=[],previous=old["total"],counts=counts,total=sum(counts.values())+old["total"],
                amplitude=max(r["independent"] for r in rows.values()),rounded=algebra(),transfer=transfer(),chart=picture)


if __name__=="__main__":
    result=review({part:trial(part) for part in PARTS})
    if result.pop("chart")!=(HERE/"comparison.svg").read_text():
        raise ArithmeticError("figure changed")
    same(result,archive("review"))
    print(result)
