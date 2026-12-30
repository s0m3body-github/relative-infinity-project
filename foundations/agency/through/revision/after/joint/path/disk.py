"""A second anticommuting pair and a product-marginal diamond."""
from math import hypot,sqrt
from random import Random
from . import score
from ..circle import same

PARTS=score.PARTS


def matrix(u):
    x,y,z=u
    return ((1+z)/2,(x-1j*y)/2,(x+1j*y)/2,(1-z)/2)


def norm(u,v,sign):
    # Sign of XX can be changed by conjugating the second state by Z.
    a=matrix(u)
    b=matrix((sign*v[0],sign*v[1],v[2]))
    def entry(i,j):
        return a[2*(i//2)+j//2]*b[2*(i%2)+j%2]
    p=(entry(0,0)+entry(0,3)+entry(3,0)+entry(3,3)).real/2
    q=(entry(1,1)-entry(1,2)-entry(2,1)+entry(2,2)).real/2
    h=(entry(0,1)-entry(0,2)+entry(3,1)-entry(3,2))/2
    value=4*((p+q)**2-4*abs(h)**2)
    same(value,(1-u[1]**2)*(1-v[1]**2)-(u[2]*v[0]*sign-u[0]*v[2])**2)
    return sqrt(max(0.,value))


def detour(b,c,d,s,t):
    # Interval upper endpoints for s,t. Both enter with nonnegative
    # coefficients in the relaxation before the triangle is applied.
    x=(1-d)*s
    w=x+d
    y=c*t-b*s
    lam=min(x,d,max(0.,(4*w-3*y)/5))
    cap=2*lam+b*s+hypot(w-2*lam,max(0.,y-lam))
    other=b*t+hypot((1-d)*t+d,c*s)
    return (cap+other)/2


def evaluate(b,d,n):
    c,e,f,mu=score.balance(b)
    assert 0<=d<=c<=1 and 0<=mu<=b and abs(e-f)<1e-12
    a=max(detour(b,c,d,sqrt(2*(j+1)/n),sqrt(2*(n-j)/n)) for j in range(n))
    eta=1/hypot(1.,c)
    limit=max(e,f,a)
    return dict(b=b,c=c,d=d,eta=eta,caps=max(e,f),mu=mu,
                product=a,limit=limit,**score.loss(eta,b,c,d,limit))


def trial(part):
    j=int(part)
    rng=Random(j+32042)
    def state():
        x=[rng.gauss(0,1) for _ in range(3)]
        h=(j/100 if rng.randrange(2) else 1.)/hypot(*x)
        return [v*h for v in x]
    vs=[norm(state(),state(),sign) for _ in range(500) for sign in (-1,1)]
    b=.16+.002*j
    grid=[i*.01 for i in range(70)]+[score.balance(b)[0]]
    z=[evaluate(b,d,1024) for d in grid]
    return dict(norm=max(vs),zero=z[0],best=min(z,key=lambda x:x["source"]),last=z[-1],
                passing=[x["d"] for x in z if x["product"]<=x["caps"]])


def review(rows):
    a=min((v["best"] for v in rows.values()),key=lambda z:z["source"])
    bound=max(v["norm"] for v in rows.values())
    assert bound<=1+1e-10
    return dict(flags=[],source=a,other=min((v["zero"] for v in rows.values()),key=lambda z:z["white"]),
                refine=[evaluate(a["b"],a["d"],n) for n in (2048,8192,32768)],
                reference=evaluate(.24,.25,8192),settings=len(rows)*71,
                norm=bound,pairs=1000*len(rows))
