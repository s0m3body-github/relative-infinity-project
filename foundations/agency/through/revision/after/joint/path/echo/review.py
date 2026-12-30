"""Check the operating points from amplitudes and the preceding outcome counts."""
from decimal import Decimal as D,localcontext,ROUND_CEILING
from math import cos,exp,fsum,log,log1p,pi,sqrt
from pathlib import Path
from functools import lru_cache
import json
from .. import review as old,rounded as r
from ...circle import same
from . import carriers,labels,field,phase,survey,certificate,receiver,energy,chart

STUDIES=dict(carriers=carriers,labels=labels,field=field,phase=phase,survey=survey,
             certificate=certificate,receiver=receiver,energy=energy)
PARTS=old.PARTS
HERE=Path(__file__).parent


@lru_cache(None)
def archive(name):
    return json.loads((HERE/(name+".json")).read_text())


def selected(key,mode):
    _,index,mu,n=key.split("/")
    T={0:1.,30:1.,35:.9999,100:.999}[int(index)]**(int(n)-1)
    row=archive("certificate")["audit"]["examples"][key][mode]
    _,b,c,d,_=survey.design(int(index))
    v=.99
    a=m=o=h=0.
    # Work directly with the signs, both conditional calibration errors and
    # their probabilities. A missing late pulse contributes zero in mean.
    for x,z,k,R,S,e,U,V,on,*_ in old.actions("plain"):
        for (u,t),prob in old.signs(5).items():
            factor=on*prob/64
            a+=sqrt(2)*factor*u*R*U*v
            late=2*sqrt(2)*factor*e*S*t*V*v*T
            if x==k:
                m+=late
                h+=2*factor*u*t*R*e*S*T*dict(source=1.,white=v,readout=v*v)[mode]
            else:
                o+=late
    same([(1-d)*a+b*m+c*o+d*h,sqrt(2)*(m+o),h],[row[k] for k in ("score","late","h")])
    lo,hi=row["lo"],row["hi"]
    counts=[]
    with localcontext() as ctx:
        ctx.prec=60
        for p,q,w in (((row["limit"]-lo)/(hi-lo),(row["score"]-lo)/(hi-lo),1),
                      (.5,.5+row["late"]/32,2),(.5,.5+row["late"]/16,2)):
            if q<=p:
                counts.append(None)
                continue
            p,q=D(p),D(q)
            rho=1-D(w)/3*(1-(p*q).sqrt()-((1-p)*(1-q)).sqrt())
            n=-(30*D(300).sqrt()).ln()/rho.ln()
            counts.append(int(n.to_integral_value(rounding=ROUND_CEILING)))
    same(counts,row["counts"])
    return row["n"]


def midpoint(item,n):
    # Recover the two earlier midpoint comparisons with the original panels.
    a,b=item["a"],item["b"]
    row=next(z for z in receiver.DATA if z["figure"]==item["row"])
    angles=list(receiver.offsets(row["gamma"],n))
    entries=[]
    for i in range(8*n):
        phi=pi*(i+.5)/(16*n)
        off=fsum(w*exp(-a*a-b*b+s*2*a*b*cos(phi+t))/2 for t,w in angles for s in (-1,1))
        entries.append((phi,log(off),log1p(-off),0.))
    z=receiver.invert(entries,row["on"],row["on_sd"])
    for k in ("closest","mean","joint"):
        same(z[k],item["counts"][k])
    return z["predicted"]


def trial(part):
    j=int(part)
    names=[]
    for name,m in STUDIES.items():
        if j>=len(m.PARTS):
            continue
        same(archive(name)["results"][part],dict(data=m.trial(part),flags=[]))
        names.append(name)
    mid=[]
    if j<36:
        item=archive("receiver")["results"][part]["data"][-1]
        mid=[midpoint(item,k) for k in (32,64,128,256)]
    return dict(old=old.trial(part),names=names,mid=mid)


def review(rows):
    z=old.review({p:row["old"] for p,row in rows.items()})
    if z.pop("chart")!=(HERE.parent/"comparison.svg").read_text():
        raise ValueError("earlier figure")
    same(z,json.loads((HERE.parent/"review.json").read_text()))
    counts={}
    for name,m in STUDIES.items():
        a=archive(name)
        keys={p for p,row in rows.items() if name in row["names"]}
        assert keys==set(m.PARTS)==set(a["results"])-{"tests"}
        same(a["flags"],{})
        same(a["audit"],m.review({p:a["results"][p]["data"] for p in m.PARTS}))
        counts[name]=len(keys)
    def discrepancy(i,k):
        return max(abs(u-v) for row in rows.values() if row["mid"]
                   for u,v in zip(row["mid"][i],row["mid"][k]))
    failed=[discrepancy(0,2),discrepancy(2,3)]
    assert min(failed)>1e-9
    selected_counts={key:[selected(key,m) for m in r.NOISE]
                     for key in archive("certificate")["audit"]["examples"]}
    pic=chart.plot(archive("field")["audit"],archive("phase")["audit"],archive("certificate")["audit"])
    return dict(flags=[],previous=z["total"],counts=counts,total=z["total"]+sum(counts.values()),
                midpoint=failed,selected=selected_counts,chart=pic)


if __name__=="__main__":
    result=review({part:trial(part) for part in PARTS})
    if result.pop("chart")!=(HERE/"comparison.svg").read_text():
        raise ArithmeticError("figure changed")
    same(result,archive("review"))
    print(result)
