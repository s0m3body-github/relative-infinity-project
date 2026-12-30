"""Full comparison including an announced gate, delivery and all earlier controls."""
from decimal import Decimal as D,localcontext,ROUND_CEILING
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb,sqrt
from pathlib import Path
import json
from .. import review as old
from ..circle import same
from . import probe,switch,score,disk,imbalance,transmission,rounded as r,chart

STUDIES=dict(probe=probe,switch=switch,score=score,disk=disk,imbalance=imbalance,
             transmission=transmission,rounded=r)
PARTS=old.PARTS
HERE=Path(__file__).parent


@lru_cache(None)
def archive(name):
    return json.loads((HERE/(name+".json")).read_text())


@lru_cache(None)
def signs(width):
    data=old.prior.archive("delivery")["results"]
    dist=r.delivery.distribution({k:x["data"] for k,x in data.items() if k!="tests"},4,"chosen")
    reliable=[sum(F(comb(32-i,j)*comb(i,width-j),comb(32,width))
                  for j in range(width//2+1,width+1)) for i in range(33)]
    z={(u,v):float(sum(p*(q if u>0 else 1-q)*(q if v>0 else 1-q)
                         for p,q in zip(dist,reliable))) for u,v in product(probe.SIGNS,repeat=2)}
    same([sum(k[0]*p for k,p in z.items()),sum(k[0]*k[1]*p for k,p in z.items())],r.votes(width))
    return z


@lru_cache(None)
def actions(name):
    e=float(r.DESIGNS[name][0])
    c,d=probe.c,probe.d
    items=[]
    for x,z,y,R,S,W in probe.KEYS:
        input_state=d.mul(probe.kraus(e,R,c.D[x]),d.proj(W,d.linear(c.r,d.Z,c.r*(-1)**y,d.X)))
        def p(g,q,sign):
            out=d.mul(d.proj(sign,c.D[q]),d.mul(g,input_state))
            return sum(t*t for t in out)/2
        for g in switch.GATES:
            k,s=switch.axis(g,z)
            on=p(g,z,S)
            leaked=p(d.I,k,s*S)
            same(on,leaked)
            items.append((x,z,k,R,S,s,W*(-1)**(x*y),W*(-1)**(k*y),on,
                          p(g,1-z,S),leaked,p(d.I,1-x,S)))
    return items


def check(name,width,v,noise):
    eta,b,c,d,limit=map(float,r.DESIGNS[name])
    q,shift,lo,hi=r.interval(b,c,d)
    g=signs(width)
    # First and second transmission errors are sampled conditionally on
    # the same corrected addresses. Independent readout noise follows.
    if noise=="readout":
        g={(i,j):sum(w*(1+i*u*v)*(1+j*t*v)/4 for (u,t),w in g.items())
           for i,j in g}
    white=v if noise=="white" else 1.
    remote=v if noise=="source" else 1.
    totals=dict(keep=0.,overwrite=0.,write=0.,leak=0.,score=0.,wire=0.)
    for x,z,k,R,S,s,U0,V0,on,wrong,leaked,saved in actions(name):
        for (u,t),weight in g.items():
            first=u*R
            mask=first*(-1)**z
            assert first*mask==(-1)**z
            U=first*U0
            V=s*t*S*V0
            value=(sqrt(2)*(q*U+2*b*V)+2*d*U*V-shift if x==k
                   else sqrt(2)*((2*(1-d)-q)*U+2*c*V)+shift)
            assert lo-1e-12<=value<=hi+1e-12
            w=weight*white/64
            # The independent remote sign noise leaves U*V unchanged.
            Y=sqrt(2)*((q*U+2*b*V) if x==k else ((2*(1-d)-q)*U+2*c*V))
            value+=(remote-1)*Y
            totals["score"]+=w*on*value
            totals["wire"]+=w*wrong*value
            for key,prob in (("keep",on),("leak",leaked),("overwrite",(on+wrong)/2)):
                totals[key]+=4*w*prob*remote*V
            # Classical writer made the complementary measurement in advance.
            totals["write"]+=4*w*saved*remote*s*t*(R if z==x else S)*V0
    base=r.profile(name,width,v,noise)
    same(totals["score"],base["score"])
    same(.99*totals["score"]+.01*totals["wire"],r.profile(name,width,v,noise,wire=.01)["score"])
    same(totals["keep"],base["late"])
    same(totals["overwrite"],base["late"]/2)
    same(totals["write"],0.)
    same(totals["leak"],totals["keep"])
    return totals


def budget(name,width,v,noise):
    row=r.profile(name,width,v,noise)
    lo,hi=row["lo"],row["hi"]
    p=[(row["limit"]-lo)/(hi-lo),.5,.5]
    q=[(row["score"]-lo)/(hi-lo),.5+row["late"]/32,.5+row["late"]/16]
    out=[]
    with localcontext() as ctx:
        ctx.prec=60
        for a,b,h in zip(map(D,p),map(D,q),(1,2,2)):
            if a>=b:
                out.append(None)
                continue
            rho=1-D(h)/3*(1-(a*b).sqrt()-((1-a)*(1-b)).sqrt())
            n=-(30*D(300).sqrt()).ln()/rho.ln()
            out.append(int(n.to_integral_value(rounding=ROUND_CEILING)))
    same(row["counts"],out)
    return out


def trial(part):
    j=int(part)
    names=[]
    for name,m in STUDIES.items():
        if j>=len(m.PARTS):
            continue
        same(archive(name)["results"][part],dict(data=m.trial(part),flags=[]))
        names.append(name)
    name=("match","plain")[j%2]
    width=r.WIDTH[(j//2)%4]
    mode=r.NOISE[(j//8)%3]
    v=1-(j//24)*.005
    action=check(name,width,v,mode)
    budget(name,width,.99,mode)
    return dict(old=old.trial(part),names=names,action=action)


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
        if name=="score":
            assert set(a["flags"])=={"tests"} and a["flags"]["tests"][0][0].endswith(".test_control")
        else:
            same(a["flags"],{})
        same(a["audit"],m.review({p:a["results"][p]["data"] for p in m.PARTS}))
        counts[name]=len(keys)
    pic=chart.plot(archive("probe")["audit"],archive("rounded")["audit"])
    return dict(flags=[],previous=z["total"],counts=counts,total=z["total"]+sum(counts.values()),
                example=check("match",5,.99,"source"),cases=len(rows),chart=pic)


if __name__=="__main__":
    result=review({part:trial(part) for part in PARTS})
    if result.pop("chart")!=(HERE/"comparison.svg").read_text():
        raise ArithmeticError("figure changed")
    same(result,archive("review"))
    print(result)
