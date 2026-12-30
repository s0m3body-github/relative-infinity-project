"""Reproduce the evidence, change the counting order, and check the sample designs."""
from decimal import Decimal as D, localcontext, ROUND_CEILING
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path
import json
from . import delivery, exchange, latch, photons, imitate, odds, plot
from .. import certificate, delay
from ..replay import same

HERE=Path(__file__).parent
STUDIES=dict(exchange=exchange, photons=photons, imitate=imitate, latch=latch, odds=odds, delivery=delivery,
             certificate=certificate, delay=delay)
SPLITS=dict(exchange=26,photons=7,imitate=7,latch=26,odds=24,delivery=11,certificate=16,delay=9)
PARTS=[f"{s}-{i}" for s,n in SPLITS.items() for i in range(n)]


@lru_cache(None)
def archive(name):
    if name in ("delay","certificate"):
        path=HERE.parent/"delay.json"
    else:
        path=HERE/(name+".json")
    return json.loads(path.read_text())


def flags(n,bad):
    # Integer generating polynomial of screening disagreements.
    p=[1]
    for i in range(n):
        a,b=(1,7) if i<bad else (7,1)
        p=[a*u+b*v for u,v in zip(p+[0],[0]+p)]
    return p


def selected(s):
    out=[]
    for r in range(9):
        ways=comb(s,r)*comb(32-s,8-r)
        if ways==0:
            out.append(F(0))
            continue
        inside,outside=flags(8,r),flags(24,s-r)
        # Either all eight selected links were flagged, or no outside link was.
        mass=inside[8]*sum(F(v,comb(8+i,8)) for i,v in enumerate(outside))
        mass+=outside[0]*sum(F(v,comb(32-i,8-i)) for i,v in enumerate(inside[:8]))
        out.append(mass*ways/8**32)
    return out


def algebra():
    with localcontext() as ctx:
        ctx.prec=60
        s=D(2).sqrt()
        u=1+s
        v=2*s*(1-(s-1)**2).sqrt()
        weight=(u-2)/(v+u-4)
        w=D(".419")
        h=(1-w)/2
        t=D(".6")
        # Supporting line for each of the three roots at t = 3/5.
        def line(i,j):
            y=(i+j*t).sqrt()
            return y-j*t/(2*y),j/(2*y)
        terms=[line(h*h,w*w+2*w*h),line(h*h,-h*h),line(w*w,h*h-w*w)]
        tangent=2*(sum(i for i,j in terms)+max(D(0),sum(j for i,j in terms)))
        edge=max(2*w+(1-w)*u,w*v+2*(1-w))
        if not tangent<edge:
            raise ArithmeticError("one-side check")
        norm=(w*w+h*h).sqrt()
        return {k:float(x) for k,x in dict(early_cap_second=u,late_cap_first=v,weight=weight,joint=edge,
                tangent=tangent,ideal=2*s*(h+norm),first=2*s*w/norm,second=s*(1+h/norm)).items()}


def budget(risk):
    with localcontext() as ctx:
        ctx.prec=60
        s=D(2).sqrt()
        w=D(".419")
        h=(1-w)/2
        g=1-2*D(risk.numerator)/D(risk.denominator)
        v=2*s*(1-(s-1)**2).sqrt()
        e=max(2*w+(1-w)*(1+s),w*v+2*(1-w))
        eta=w/(w*w+h*h).sqrt()
        gain=g*2*s
        keep=gain*(1+(1-eta**2).sqrt())/2
        write=gain*(eta+(1-eta**2).sqrt())/2
        z=w*gain*eta+(1-w)*keep
        def need(a,b,n):
            overlap=(a*b).sqrt()+((1-a)*(1-b)).sqrt()
            factor=1-(1-overlap)*n/3
            return int((D(270000).ln()/(-2*factor.ln())).to_integral_value(rounding=ROUND_CEILING))
        sizes=[need((4+e)/8,(4+z)/8,1),
               need(D(".5"),D(".5")+keep/32,2),
               need(D(".5"),D(".5")+(keep-write)/16,2)]
        if z<=e or keep<=write:
            raise ArithmeticError("nonpositive target")
        return dict(n=max(sizes),components=sizes,score=float(z),edge=float(e))


def trial(part):
    s,i=part.split("-")
    m=STUDIES[s]
    history=archive(s)["results"]
    keys=m.PARTS[int(i)::SPLITS[s]]
    for p in keys:
        k="d"+p if s=="delay" else p
        item=m.trial(p)
        same(history[k],dict(data=item,flags=[]))
        if s=="delivery":
            same(item["chosen"],list(map(str,selected(int(p)))))
    return dict(n=len(keys))


def review(rows):
    counts={}
    for s,m in STUDIES.items():
        z=archive(s)
        counts[s]=sum(rows[f"{s}-{i}"]["n"] for i in range(SPLITS[s]))
        if counts[s]!=len(m.PARTS):
            raise ArithmeticError("missing inputs")
        if s=="odds":
            if set(z["flags"])!={"test_arm"}:
                raise ArithmeticError("missing original failure")
        else:
            same(z["flags"],{})
        prefix="d" if s=="delay" else ""
        if s not in ("certificate","delay") and set(z["results"])-{"tests"}!=set(m.PARTS):
            raise ArithmeticError("coverage")
        inputs={p:z["results"][prefix+p]["data"] for p in m.PARTS}
        expected=z["audit"]
        if s in ("certificate","delay"):
            expected=expected["sharing" if s=="certificate" else "deadlines"]
        same(expected,m.review(inputs))
    alt=algebra()
    rows4={p:archive("delivery")["results"][p]["data"] for p in delivery.PARTS}
    dist=delivery.distribution(rows4,4,"chosen")
    budgets={"ideal":budget(F(0))}
    for width in (3,5,7):
        # Count subsets by their correct votes instead of their incorrect votes.
        error=sum(p*F(sum(comb(32-i,j)*comb(i,width-j) for j in range((width+1)//2)),comb(32,width))
                  for i,p in enumerate(dist))
        original=archive("delivery")["audit"]["results"]["chosen"]["4"]["table"][width//2]
        same(original["risk"],float(error))
        check=budget(error)
        same(original["n"],check["n"])
        same(original["mean"],check["score"])
        budgets[str(width)]=check
    pic=plot.chart([archive("photons")["results"][str(i)]["data"] for i in range(7)],alt)
    return dict(flags=[],counts=counts,total=sum(counts.values()),algebra=alt,budgets=budgets,chart=pic)


if __name__=="__main__":
    result=review({part:trial(part) for part in PARTS})
    if result.pop("chart")!=(HERE/"comparison.svg").read_text():
        raise ArithmeticError("figure changed")
    same(result,json.loads((HERE/"review.json").read_text()))
    print(result)
