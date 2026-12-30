"""An energy condition on every local memory input, allowing interstage processing."""
from fractions import Fraction as F
from itertools import product
from math import cos,sin,pi,sqrt
from random import Random
from . import labels as l, certificate as cert, survey as s
from .. import rounded as r

PARTS=[str(i) for i in range(101)]
TABLE=[[l.net(i,j) for j in l.INDEX] for i in l.INDEX]


def cost(p):
    assert 0<=p<=1
    return min(F(2),r.up(4*p-3*p*p)+p) if p else F(0)


def vacuum(p,j):
    # Returned mode and two-dimensional reference. Trace out the optical mode
    # to obtain the exact reference with which to pair the vacuum.
    a=Random(j).uniform(0,pi)
    u=[sqrt(1-p),0.,sqrt(p)*cos(a),sqrt(p)*sin(a)]
    v=[x*y for x in u for y in u]
    for i,k in product(range(2),repeat=2):
        v[4*i+k]-=v[4*i+k]+v[4*(i+2)+k+2]
    return l.norm(v,4)


def memory(seed,n):
    # A qubit memory in the XZ plane. Each pulse is read in the +,- basis.
    # Rotate or reflect the existing Bloch vector depending on the click.
    rng=Random(seed+903)
    mu=(seed+1)/2000
    def transform(sign):
        a=rng.uniform(-pi,pi)
        return cos(a),-sign*sin(a),sin(a),sign*cos(a)
    def stage():
        left,right=transform(1),transform(-1)
        V=l.mean([left,right])
        def pick():
            p=mu*rng.random()
            q=.5+rng.choice([-1,1])*sqrt(p*(1-p))
            return tuple(q*x+(1-q)*y for x,y in zip(left,right))
        maps=[pick() for _ in l.INDEX]
        return maps,[l.sub(m,V) for m in maps]
    stages=[stage() for _ in range(n)]
    actual=[[] for _ in l.INDEX]
    diff=[[] for _ in l.INDEX]
    for labels in product(l.INDEX,repeat=n):
        g=0
        a=b=(1.,0.,0.,1.)
        for k,(maps,deltas) in zip(labels,stages):
            g=TABLE[g][k]
            a=l.sw.d.mul(maps[k],a)
            b=l.sw.d.mul(deltas[k],b)
        actual[g].append(a)
        diff[g].append(b)
    def centered(groups):
        x=[l.mean(t) for t in groups]
        return [l.sub(m,l.mean(x)) for m in x]
    x,y=centered(actual),centered(diff)
    err=max(abs(p-q) for u,v in zip(x,y) for p,q in zip(u,v))
    def size(z):
        a,b,c,d=z
        t=a*a+b*b+c*c+d*d
        return sqrt((t+sqrt(max(0.,t*t-4*(a*d-b*c)**2)))/2)
    observed=sum(map(size,x))/8
    bound=2*float(cost(F(seed+1,2000)))**n
    assert observed<=bound+1e-12
    return dict(error=err,observed=observed,bound=bound)


def rare(mu,n):
    # One shared classical draw triggers n orthogonal one-photon reports.
    return dict(shared=mu,independent=mu**n,claim=float(cost(F(str(mu))))**n)


def budget(j,mu,n,tau,model):
    b,c,d,old=cert.coeffs(j)
    epsilon=cost(F(mu))**n
    if model=="exchange":
        if j!=0 or epsilon>F(22,100):
            return None
        cap=old
    else:
        cap=cert.upward(old+min(2,2*epsilon)*(r.up(F(2))*(b+c)+d),10**8)
    counts=[s.point(s.design(j),float(cap),tau**(n-1),m)["n"] for m in r.NOISE]
    return dict(limit=float(cap),counts=counts,epsilon=float(epsilon))


def trial(part):
    j=int(part)
    p=j/100
    v=vacuum(p,j)
    limit=float(cost(F(j,100)))
    assert v<=limit+1e-12
    return dict(vacuum=v,limit=limit,memory=memory(j,2+j%3),rare=rare(.01,4))


def review(rows):
    err=max(z["memory"]["error"] for z in rows.values())
    assert err<1e-11
    results={}
    for mu in ("0.001","0.01","0.05"):
        for tau in s.TAU:
            for j,m in ((0,"exchange"),(0,"any"),(101,"any")):
                key=f"{m}/{j}/{mu}/{tau}"
                z=[budget(j,mu,n,tau,m) for n in range(1,9)]
                best=[s.best([v["counts"][i],n+1] if v and v["counts"][i] else None
                             for n,v in enumerate(z)) for i in range(3)]
                results[key]=dict(best=best,rows=z)
    return dict(flags=[],error=err,rare=rows["0"]["rare"],results=results)
