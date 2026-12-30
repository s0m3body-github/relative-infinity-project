"""Competing explanations of the reported pairs. Endpoint noise is fitted separately."""
from functools import lru_cache
from itertools import product
from math import sqrt
from . import photons, exchange as e

d=e.d
PARTS=photons.PARTS
GROUPS=("one_side","local_or_record","separate")


@lru_cache(None)
def run(t,eta,projection,write):
    first=second=prob=0.
    D=(d.Z,d.X)
    for x,z,y in product(range(2),repeat=3):
        W=d.linear(sqrt(t),d.Z,(-1)**y*sqrt(1-t),d.X)
        for r,v in product(e.SIGNS,repeat=2):
            B=d.proj(v,W)
            if x in write:
                A=d.linear(projection,D[x],sqrt(1-projection**2),D[1-x])
                ops=[(r,d.proj(r,A))]
            else:
                K=e.kraus(eta,r,D[x])
                ops=[(s,d.mul(d.proj(s,D[z]),K)) for s in e.SIGNS]
            for s,M in ops:
                p=sum(b*b for b in d.mul(M,B))/16
                prob+=p
                first+=4*p*r*v*(-1)**(x*y)
                second+=4*p*s*v*(-1)**(z*y)
    e.same(prob,1.)
    return first,second


def perform(eta,flip1=0.,flip2=0.):
    a,b=run(2/3,eta,2*sqrt(2)/3,(0,))
    return a*(1-2*flip1),b*(1-2*flip2)


def components():
    return dict(low_first=run(.5,1/sqrt(2),0.,()),
                low_second=run(.5,sqrt(1-(sqrt(2)-1)**2),0.,()),
                record=run(.5,1.,.9,(0,1)))


def raw(name):
    if name=="one_side":
        return perform(.6)
    z=components()
    a,f={"local_or_record":("record",.41),"separate":("low_second",.45)}[name]
    return tuple(f*u+(1-f)*v for u,v in zip(z[a],z["low_first"]))


def fit(pair,name="one_side"):
    base=raw(name)
    flips=[(1-x/b)/2 for x,b in zip(pair,base)]
    if not all(0<=v<=.5 for v in flips):
        return None
    outcome=[b*(1-2*v) for b,v in zip(base,flips)]
    e.same(list(pair),outcome)
    return flips


def weighted_support(pair):
    # All weights on a thousandth grid. Criterion for a mixture of a classical
    # transcript and a physically preassigned first table. Separate from fit().
    def excess(w):
        return w*pair[0]+(1-w)*pair[1]-e.limits(.5,w)["split"]
    w=max([i/1000 for i in range(1001)]+[1/3],key=excess)
    return dict(w=w,excess=excess(w))


def trial(part):
    rz=photons.trial(part)
    xy=rz["observed"]
    off=[0.,0.] if not rz["figure"] else [v["read_error"] for v in rz["figure"]["read"]]
    widths=[2*u+v for u,v in zip(rz["error"],off)]
    corners=[[x+p*u for x,p,u in zip(xy,signs,widths)] for signs in product(e.SIGNS,repeat=2)]
    ans={}
    for name in GROUPS:
        base=raw(name)
        ans[name]=dict(residual=[x-y for x,y in zip(base,xy)],fitted=fit(xy,name),
                       all_corners=all(fit(c,name) is not None for c in corners))
    return dict(id=rz["id"],published=not rz["figure"],data=xy,strategies=ans,
                test=weighted_support(xy),adverse=weighted_support(corners[0]))


def review(rows):
    a=[rows[p] for p in PARTS if rows[p]["published"]]
    def passing(k):
        return {name:[r["id"] for r in a if r["strategies"][name][k]] for name in GROUPS}
    return dict(flags=[],components=components(),bases={m:raw(m) for m in GROUPS},
                fitted=passing("fitted"),full_rectangle=passing("all_corners"),
                scores={r["id"]:r["test"] for r in a})


if __name__=="__main__":
    print(review({p:trial(p) for p in PARTS}))
