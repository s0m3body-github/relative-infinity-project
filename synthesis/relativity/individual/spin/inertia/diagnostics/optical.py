"""Replay the three emission rules on optical fits with no timing objective."""
from fractions import Fraction as F
import io
import json
from math import sin, radians, pi
import sys
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import transport as t
from .transport import I,U,h

SOURCE=dict(previous=t.SOURCE,files={k:sha(t.HERE/k) for k in
            ("optical.py","optical.md","test_optical.py","geometry.json")})
RECORDS=json.loads((t.HERE/"geometry.json").read_bytes())["records"]
GRID=dict(index=list(range(260)))
K=tuple(map(float,t.K))
CAP=F(1)+F(2,10**11)
EDGES={"survey":F(h.a.p.L),"eclipses2":h.band("eclipses",2)[0],
       "eclipses1":h.band("eclipses",1)[0]}
LAWS=("prompt","frozen","transport")


def speed(k1,k2,r1,r2,inc,inertias=K):
    a,b=k1/(k1+k2),k2/(k1+k2)
    v=(k1+k2)/(299792.458*sin(radians(inc)))
    return dict(G=1.e12*192*pi/5*v**5*a*b,
                feedback=3*(inertias[0]*r1*r1/a+inertias[1]*r2*r2/b),
                frequencies=[2*(r1**3/b)**.5,2*(r2**3/a)**.5])


def crossing(k1,r1,r2,inc,edge):
    # Guard the sign for the entire bracket. Evaluate segment endpoints with
    # outward rounding so the low side stays strictly below the target.
    a,b,d,z=map(lambda x:I(F(x)),(k1,r1,r2,inc))
    g1=3*t.K[0]*b*b
    g2=3*t.K[1]*d*d
    m=g1*500/a+g2*a/220
    if (1-g1-g2-2*m).a<=0:
        raise ArithmeticError("monotonicity")
    scale=I(1)/(F("299792.458")*h.r.cos_bound((90-z)*h.r.PI/180))
    def margin(x):
        total=a+x
        v=total*scale
        g=10**12*192*h.r.PI/5*v*v*v*v*v*a*x/(total*total)
        return g*CAP*CAP/(1-g1*total/a-g2*total/x)-edge
    lo,hi=F(220),F(500)
    if margin(lo).low>=0:
        return dict(below=220)
    if margin(hi).high<0:
        return dict(above=500)
    if margin(lo).high>=0 or margin(hi).low<=0:
        raise ArithmeticError("endpoint sign")
    for _ in range(32):
        mid=(lo+hi)/2
        test=margin(mid)
        if test.high<0:
            lo=mid
        elif test.low>0:
            hi=mid
        else:
            break
    return dict(lower=float(lo),upper=float(hi))


def evaluate(index):
    record=RECORDS[index]
    theta=record["theta"]
    k1,k2=theta[9],record["k2"]
    state=[float(v) for v in h.r.b.geometry(k1,k2,*theta[:3])]
    aux=speed(k1,k2,*theta[:3])
    # Some adverse optical fits give a mass above the original cube-root domain.
    z=h.a.unrestricted(state)
    masses=[z["m1"],z["m2"]]
    radii=[z["r1"],z["r2"]]
    G=-z["reference"]
    f=sum(k*v for k,v in zip(t.K,t.feedback(*masses,*radii),strict=True))
    freq=[h.frequency(*pair) for pair in zip(masses,radii,strict=True)]
    delta=max(abs(float(G.low)-aux["G"]),abs(float(f.low)-aux["feedback"]),
              *(abs(float(v.low)-p) for v,p in zip(freq,aux["frequencies"],strict=True)))
    if delta>1.e-9 or f.high>=1 or abs(float(z["k1"].low)-k1)>1.e-6:
        raise ArithmeticError("velocity and mass reconstructions disagree")
    optical={}
    for name in h.BOXES:
        obs=(*state,k1)
        optical[name]=all(bounds.low<=F(value)<=bounds.high for bounds,value in
                          zip(h.box(name,2),obs,strict=True))
    upper=G*CAP*CAP/(1-f)
    limits={key:dict(excluded=upper.high<L,power_floor=float(((1-f)*L/G).low),
                     k2=crossing(k1,*theta[:3],L)) for key,L in EDGES.items()}
    powers={}
    for pct in (100,1,5,10):
        lag=[F(pct,100)]*2
        q=t.power(masses,freq,lag)
        if abs(t.direct(state,lag)-float(q.low))>2.e-11 or q.high>CAP**2:
            raise ArithmeticError("direct sum or normalization")
        powers[pct]=q
    cases={}
    for pct in (1,5,10):
        ell=F(pct,100)
        prompt=G/(1-f*(1-ell))
        cases[str(pct)]={key:t.rate(prompt*value) for key,value in
                         zip(LAWS,[I(1),powers[100],powers[pct]],strict=True)}
        cases[str(pct)]["heat"]=t.heat(masses,prompt*powers[pct],[ell*(1-ell)]*2)
    return dict(name=record["name"],fold=record["fold"],speed=record["speed"],state=state,
                k1=k1,k2=k2,optical=optical,G=aux["G"],feedback=aux["feedback"],
                discrepancy=delta,ceiling=float(upper.high),ceiling96=upper.b,
                limits=limits,cases=cases)


def summarize(rows):
    out={}
    for pct in ("1","5","10"):
        tab={}
        for gate in ("survey","eclipses1","eclipses2","harmonic1"):
            ok=lambda v,key:v["cases"][pct][key]["passes"][gate]
            entry={key:sum(ok(v,key) for v in rows) for key in LAWS}
            entry["gr_only"]=sum(ok(v,"prompt") and not ok(v,"transport") for v in rows)
            entry["recovered"]=sum(ok(v,"prompt") and ok(v,"transport") and
                                   not ok(v,"frozen") for v in rows)
            entry["lost"]=sum(ok(v,"frozen") and not ok(v,"transport") for v in rows)
            entry["optical_and_timing"]={name:{key:sum(v["optical"][name] and ok(v,key)
                                    for v in rows) for key in LAWS} for name in h.BOXES}
            if gate in EDGES:
                entry["too_slow_even_prompt"]=sum(v["limits"][gate]["excluded"] for v in rows)
            tab[gate]=entry
        out[pct]=tab
    return dict(n=len(rows),scores=out)


def score():
    data,ids=collect("j0651-optical-debug-trials",GRID,lambda q:q["sources"]==SOURCE)
    log=io.StringIO()
    run=unittest.TextTestRunner(stream=log).run(unittest.defaultTestLoader.loadTestsFromName(
         __package__+".test_optical"))
    if not run.wasSuccessful():
        raise ValueError(log.getvalue()[-1600:])
    rows=[data[i,]["row"] for i in GRID["index"]]
    groups={}
    for v in rows:
        _,radius,shape=v["name"].split("/")
        tag="full" if v["fold"]=="all" else "fold"
        groups.setdefault("/".join((tag,v["speed"],radius,shape)),[]).append(v)
    adverse=min(z[law]["eleven"] for v in rows for z in v["cases"].values() for law in LAWS)
    if len(groups)!=16 or adverse<=h.r.EC.THRESHOLD[11]:
        raise ArithmeticError("adverse clock or exposures")
    return dict(sources=SOURCE,tests=run.testsRun,inputs=ids,unit=U,adverse_min=adverse,
                max_discrepancy=max(v["discrepancy"] for v in rows),
                summary={name:summarize(z) for name,z in groups.items()},rows=rows)


if __name__=="__main__":
    action,*args=sys.argv[1:]
    if action=="score":
        evidence("summary",score())
    elif action=="trials":
        i=int(args[0])
        evidence("reading",dict(parameters=dict(index=i),sources=SOURCE,row=evaluate(i)))
    verdict("diagnostic")
