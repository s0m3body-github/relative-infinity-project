"""Upper bounds and prompt witnesses at unchanged Gemini fractional eclipse shapes."""
import io
import json
import sys
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import optical as o
from .optical import F,I,h,U,EDGES,K

SOURCE=dict(previous=o.SOURCE,files={k:sha(o.t.HERE/k) for k in
            ("shape.py","shape.md","test_shape.py")})
RECORDS=[v for v in o.RECORDS if v["speed"]=="free"]
RELEASES=("all","M1","M2","R1","R2","inclination","primary")
GRID=dict(index=list(range(100)),calibration=list(h.BOXES))
LIMIT=I(220,500)
WIDE=I(F("588.8"),F("644.4"))
SUM=I.raw(WIDE.a+LIMIT.a,WIDE.b+LIMIT.b)
LEVELS=(32,128,512)


def inputs(record,calibration):
    theta=record["theta"]
    a,b,inc=(I(F(z)) for z in theta[:3])
    D=F("299792.458")*h.r.cos_bound((90-inc)*h.r.PI/180)
    axis=F(h.r.P)/(2*h.r.PI*D*F(h.r.EC.R_SUN_SECONDS))
    M=F(h.r.P)/(2*h.r.PI*F(h.r.EC.T_SUN)*D*D*D)
    # 1 / D**5 has only about 32 dyadic units at the km/s scale.
    # Invert before taking powers to keep the numerical precision.
    inv=I(1)/D
    coef=(10**12*192*h.r.PI/5)*inv*inv*inv*inv*inv
    box=h.box(calibration,2)
    return dict(radii=(a*axis,b*axis),inc=inc,box=box,
                f1=3*F(K[0])*a*a,f2=3*F(K[1])*b*b,M=M,coef=coef)


def meet(*ranges):
    a=max(q.a for q in ranges)
    b=min(q.b for q in ranges)
    return I.raw(a,b) if a<=b else None


def cell(q,S,release):
    x,y,a,b,i,k=q["box"]
    if release!="inclination" and not q["inc"].overlaps(i):
        return None
    if release!="R1" and not (S*q["radii"][0]).overlaps(a):
        return None
    if release!="R2" and not (S*q["radii"][1]).overlaps(b):
        return None
    unit=q["M"]*S*S
    kr=[WIDE if release=="primary" else k,S-LIMIT]
    if release!="M1":
        kr.append(S-x/unit)
    if release!="M2":
        kr.append(y/unit)
    first=meet(*kr)
    if first is None:
        return None
    second=meet(S-first,LIMIT)
    if second is None:
        return None
    g=q["coef"]*S*S*S*first*second
    if 2*first.a>=S.b:
        bound=q["coef"]*S*S*S*I.raw(first.a,first.a)*(S-I.raw(first.a,first.a))
        g=I.raw(g.a,min(g.b,bound.b))
        if g.a>g.b:
            raise ArithmeticError("product bound")
    f=q["f1"]*S/first+q["f2"]*S/second
    if f.b>=U:
        raise ArithmeticError("feedback")
    return first,second,g,f


def point(q,S,k,release):
    x,y,a,b,i,speed=q["box"]
    first,second=I.raw(k,k),I.raw(S-k,S-k)
    total=I.raw(S,S)
    unit=q["M"]*total*total
    checks=[("primary",first,WIDE if release=="primary" else speed),("other",second,LIMIT),
            ("M1",unit*second,x),("M2",unit*first,y),("R1",q["radii"][0]*total,a),
            ("R2",q["radii"][1]*total,b),("inclination",q["inc"],i)]
    if not all(cut.a<=v.a<=v.b<=cut.b for name,v,cut in checks
               if name!=release or name=="primary"):
        return None
    g=q["coef"]*total*total*total*first*second
    f=q["f1"]*total/first+q["f2"]*total/second
    return g,f


def witness(q,S,release,bands):
    mid=(S.a+S.b)//2
    z=cell(q,I.raw(mid,mid),release)
    if z is None:
        return {}
    out={}
    for step in (1,5,9):
        k=z[0].a+(z[0].b-z[0].a)*step//10
        pair=point(q,mid,k,release)
        if pair is None:
            continue
        g,f=pair
        for key,(a,b) in bands.items():
            value=min(1.,max(0.,float((1-g.low/((a+b)/2))/f.low)))
            mag=g/(1-f*F(value))
            if a<=mag.low<=mag.high<=b:
                out[key]=dict(k1=k/U,k2=(mid-k)/U,spin=value,signed=-float(mag.low),
                              dyadic96=[k,mid-k,mag.a,mag.b])
        if len(out)==len(bands):
            break
    return out


def evaluate(index,calibration):
    rec=RECORDS[index]
    q=inputs(rec,calibration)
    bands=dict(eclipses2=h.band("eclipses",2),eclipses1=h.band("eclipses",1),
               survey=(F(h.a.p.L),F(h.a.p.H)))
    out={}
    for release in RELEASES:
        levels={}
        examples={}
        for n in LEVELS:
            largest=kept=0
            for j in range(n):
                S=h.cell(SUM,j,n)
                z=cell(q,S,release)
                if z is None:
                    continue
                kept+=1
                g,f=z[2:]
                hi=(g*o.CAP*o.CAP/(1-f)).b
                largest=max(largest,hi)
                possible={k:(a,b) for k,(a,b) in bands.items()
                          if k not in examples and a<=F(hi,U) and b>=g.low}
                if possible:
                    examples.update(witness(q,S,release,possible))
            levels[str(n)]=[kept,largest]
        if any(levels[str(2**j)][1]<levels[str(2**(j+2))][1] for j in (5,7)):
            raise ArithmeticError("lost outer cover under subdivision")
        cap=min(v for _,v in levels.values())
        if any(x["dyadic96"][2]>cap for x in examples.values()):
            raise ArithmeticError("example outside upper bound")
        status={key:("disjoint" if cap==0 else "slow" if F(cap,U)<a else
                     "witness" if key in examples else "open") for key,a in EDGES.items()}
        out[release]=dict(cover=levels,upper=(cap/U if cap else None),status=status,examples=examples)
    return dict(name=rec["name"],fold=rec["fold"],calibration=calibration,limits=out)


def score():
    # Allow one homogeneous batch of the precision-corrected trials. Only
    # the reduction and its point/range regression changed after this batch.
    archived=dict(SOURCE,files=dict(SOURCE["files"],**{
        "shape.py":"df8ed8acf2a21f25d2e160d89a57f7854e629d34df4eabbb0f6a4f52c07bab91",
        "test_shape.py":"de2fe5547374f197d4b02d00bea7e20364af41f1a527295f008d6f161ae4bbc5"}))
    data,ids=collect("j0651-shape-debug-trials",GRID,lambda v:v["sources"] in (SOURCE,archived))
    trial_sources=next(iter(data.values()))["sources"]
    if any(v["sources"]!=trial_sources for v in data.values()):
        raise ValueError("mixed shape trial revisions")
    log=io.StringIO()
    run=unittest.TextTestRunner(stream=log).run(unittest.defaultTestLoader.loadTestsFromName(
         __package__+".test_shape"))
    if not run.wasSuccessful():
        raise ValueError(log.getvalue()[-1600:])
    rows=[data[i,c]["row"] for i in GRID["index"] for c in GRID["calibration"]]
    groups={}
    for row in rows:
        _,radius,shape=row["name"].split("/")
        tag="full" if row["fold"]=="all" else "fold"
        key="/".join([row["calibration"],tag,radius,shape])
        summary=groups.setdefault(key,{})
        for release,v in row["limits"].items():
            for goal,label in v["status"].items():
                totals=summary.setdefault(release+"/"+goal,dict(disjoint=0,slow=0,witness=0,open=0))
                totals[label]+=1
    return dict(sources=SOURCE,trial_sources=trial_sources,inputs=ids,unit=U,
                tests=run.testsRun,groups=groups,rows=rows)


if __name__=="__main__":
    action,*args=sys.argv[1:]
    if action=="score":
        evidence("summary",score())
    elif action=="trials":
        par=dict(index=int(args[0]),calibration=args[1])
        evidence("reading",dict(parameters=par,sources=SOURCE,row=evaluate(**par)))
    verdict("diagnostic")
