"""A randomized three-arm test with conditional bounds and a fixed power target."""
from itertools import product
from functools import lru_cache
from math import ceil, exp, log, log1p, sqrt
from . import latch as l

DESIGNS=("primary","simple","joint")
PROFILES=((1.,0.),(.99,0.),(1.,.01),(.95,.02))
CASES=list(product(DESIGNS,l.CAL,PROFILES))
PARTS=[str(i) for i in range(len(CASES))]
TAGS=("keep","overwrite","write")
TESTS=("edge","overwrite","write")


@lru_cache(None)
def device(design):
    w={"primary":1/3,"simple":.4,"joint":.419}[design]
    if design=="primary":
        return w,.8,2*sqrt(10)/3
    r=l.bounds(w)
    return w,r["eta"],r["edge"]


def stream(tag,first,second,w):
    if tag not in TAGS or first not in (-1,1) or second not in (-1,1):
        raise ValueError("unscored trial")
    out={"edge":(1+w*first+(1-w)*second)/2 if tag=="keep" else None}
    for control in TAGS[1:]:
        out[control]=(1+(1 if tag=="keep" else -1)*second)/2 if tag in ("keep",control) else None
    return out


def log_factor(p0,p1,u):
    if u is None:
        return 0.
    if not 0<=u<=1 or not 0<p0<p1<1:
        raise ValueError("invalid test")
    return u*log(p1/p0)+(1-u)*log((1-p1)/(1-p0))


def decay(p0,p1,share):
    diff=((sqrt(p1)-sqrt(p0))**2+(sqrt(1-p1)-sqrt(1-p0))**2)/2
    return log1p(-share*diff)


def miss(p0,p1,share,n):
    return sqrt(300)*exp(n*decay(p0,p1,share))


def target(p0,p1,share):
    if p1<=p0:
        return None
    n=ceil(-log(30*sqrt(300))/decay(p0,p1,share))
    return dict(p0=p0,p1=p1,share=share,n=n,miss=miss(p0,p1,share,n))


def case(design,k,visibility,wire,allowance):
    w,eta,bound=device(design)
    g=visibility*l.quality(k)
    a=g*l.B*eta
    f=sqrt(1-eta**2)
    b=g*l.B*(1+f)/2
    scores=dict(first=a,keep=b*(1-wire),overwrite=b/2,write=g*l.B*(eta+f)*(1-wire)/2)
    mean=w*a+(1-w)*scores["keep"]
    raw=[.5+bound/8,.5,.5]
    goal=[.5+mean/8,*[.5+(scores["keep"]-scores[tag])/16 for tag in TAGS[1:]]]
    streams={name:target(z+allowance,t,p) for name,z,t,p in zip(TESTS,raw,goal,(1/3,2/3,2/3))}
    n=max(r["n"] for r in streams.values()) if all(streams.values()) else None
    return dict(design=design,k=k,w=w,eta=eta,visibility=visibility,wire=wire,allowance=allowance,
                scores=scores,mean=mean,edge=bound,room=min(t-z for z,t in zip(raw,goal)),
                streams=streams,budget=n)


def attack():
    # The right sign uses a fair prior bit b. Leak h xor j to the first latch.
    a=b=fair=0.
    for x,y,h,j,secret in product((0,1),repeat=5):
        r=secret^h^j
        z=r^h^j
        v=secret&y
        a+=(-1)**(r^v^(x&y))/8
        b+=(-1)**(v^(z&y))/8
        fair+=z/32
    return dict(fair=fair,early=a,late=b,primary=(a+2*b)/3)


def validate(r):
    # Check both chords for all scores the randomized arms can yield.
    for tag,a,b in product(TAGS,(-1,1),(-1,1)):
        for name,u in stream(tag,a,b,r["w"]).items():
            z=r["streams"][name]
            if u is None or z is None:
                continue
            p,q=z["p0"],z["p1"]
            f=exp(log_factor(p,q,u))
            if f>u*q/p+(1-u)*(1-q)/(1-p)+1e-12:
                raise ArithmeticError("test chord")
            if 1/sqrt(f)>u*sqrt(p/q)+(1-u)*sqrt((1-p)/(1-q))+1e-12:
                raise ArithmeticError("power chord")
            if z["miss"]>1/30+1e-13:
                raise ArithmeticError("miss")


def trial(part):
    name,k,(v,m)=CASES[int(part)]
    cases=[case(name,k,v,m,i/10000) for i in range(251)]
    for r in cases:
        validate(r)
    good=[r for r in cases if r["budget"] is not None]
    if any(x["budget"]>y["budget"] for x,y in zip(good,good[1:])) or cases[:len(good)]!=good:
        raise ArithmeticError("nonmonotone")
    return dict(zero=cases[0],one_per_thousand=cases[10]["budget"],one_percent=cases[100]["budget"],
                last=good[-1]["allowance"] if good else None)


def review(rows):
    clean={}
    for name in DESIGNS:
        clean[name]={r["zero"]["k"]:[r["zero"]["budget"],r["one_per_thousand"],r["one_percent"]]
                     for r in rows.values() if r["zero"]["design"]==name and
                     (r["zero"]["visibility"],r["zero"]["wire"])==(1.,0.)}
    return dict(flags=[],attack=attack(),clean=clean,example=case("primary","4",1.,0.,0.),
                joint=case("joint","ideal",1.,0.,0.))


if __name__=="__main__":
    print(review({p:trial(p) for p in PARTS}))
