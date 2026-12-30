"""A hidden flip of an earlier record and a fresh second input control the axis."""
from itertools import product
from math import hypot, sqrt
from .exchange import B, d, kraus, limits, same

PARTS=[str(i) for i in range(101)]
BITS=(0,1)
MODES=("clear","overwrite","ignore","drop","write","fresh","hidden","leak")
CAL=["ideal",*map(str,d.learn.K)]


def one_side(w):
    # Classical for x=0, quantum for x=1. Reverse the axes to exchange roles.
    a,b=w,(1-w)/2
    def terms(t):
        return hypot((a+b)*sqrt(t),b*sqrt(1-t)), b*sqrt(1-t),hypot(a*sqrt(1-t),b*sqrt(t))
    lo,hi=0.,1.
    for _ in range(52):
        t=(lo+hi)/2
        l,m,r=terms(t)
        slope=((a+b)**2-b*b)/l-b/sqrt(1-t)+(b*b-a*a)/r
        if slope>0:
            lo=t
        else:
            hi=t
    t=(lo+hi)/2
    bound=2*sum(map(max,terms(lo),terms(hi)))
    # An explicit asymmetric apparatus for the chosen t.
    u,v=sqrt(t),sqrt(1-t)
    c,e=(a+b)*u,b*v
    p,h=c/hypot(c,e),e/hypot(c,e)
    eta=a*v/hypot(a*v,b*u)
    f=b*u/hypot(a*v,b*u)
    first=2*(p*u+eta*v)
    second=p*u+h*v+v+f*u
    score=w*first+(1-w)*second
    same(score,2*sum(terms(t)))
    return dict(t=t,first=first,second=second,achieved=score,upper=max(bound,score))


def bounds(w):
    z=limits(.5,w)
    edge=one_side(w)
    eta=sqrt(1-(sqrt(2)-1)**2)
    late=z["kept"] if z["eta"]>=eta else B*w*eta+2*(1-w)
    stop=max(z["local_first"],late,edge["upper"])
    return dict(w=w,eta=z["eta"],kept=z["kept"],record=z["record"],
                one=edge["upper"],t=edge["t"],early_low=z["local_first"],late_low=late,
                edge=stop,gap=z["kept"]-stop)


def link(A,qubit,state):
    out=[0.]*8
    for i,c in enumerate(state):
        for j in BITS:
            k=(i & ~(1<<qubit)) | (j<<qubit)
            out[k]+=c*A[2*j+((i>>qubit)&1)]
    return out


def swap(state):
    # Site register at bit 1 and possible returning field at bit 2.
    return [state[(i&1)|((i&2)<<1)|((i&4)>>1)] for i in range(8)]


def route(eta,x,y,mode):
    D=(d.Z,d.X)
    W=d.linear(2/B,d.Z,2*(-1)**y/B,d.X)
    initial=[1/sqrt(2),0.,0.,1/sqrt(2),0.,0.,0.,0.]
    for r in BITS:
        state=link(kraus(eta,(-1)**r,D[x]),1,initial)
        if mode in ("fresh","hidden"):
            state=swap(state)
        if mode=="hidden":
            state=swap(state)
        # A writer measures before the late inputs and retains just two signs.
        branches=[(None,state)] if mode!="write" else [
            (o,link(d.proj((-1)**o,D[1-x]),1,state)) for o in BITS]
        for saved,psi in branches:
            for h,j,v in product(BITS,repeat=3):
                mark=(v if mode in ("overwrite","leak") else r)^h
                z=r^h^j
                requested=mark^j
                if mode=="ignore":
                    requested=j
                if mode=="drop":
                    requested=mark
                if mode=="leak":
                    requested=r^h^j
                for a,b in product(BITS,repeat=2):
                    if saved is not None:
                        if a!=(r if requested==x else saved):
                            continue
                        action=psi
                    else:
                        action=link(d.proj((-1)**a,D[requested]),1,psi)
                    final=link(d.proj((-1)**b,W),0,action)
                    prob=sum(c*c for c in final)/32
                    yield prob,r,z,a,b


def paths(eta):
    values={}
    for mode in MODES:
        mass=first=second=0.
        for x,y in product(BITS,repeat=2):
            for p,r,z,a,b in route(eta,x,y,mode):
                mass+=p
                first+=4*p*(-1)**(r+b+x*y)
                second+=4*p*(-1)**(a+b+z*y)
        same(mass,1.)
        same(first,B*eta)
        full=B*(1+sqrt(max(0.,1-eta**2)))/2
        theory=dict(clear=full,overwrite=full/2,ignore=full/2,drop=full/2,fresh=0.,
                    write=B*(eta+sqrt(max(0.,1-eta**2)))/2,hidden=full,leak=full)
        same(second,theory[mode])
        values[mode]=dict(first=first,second=second)
    return values


def quality(k):
    return 1. if k=="ideal" else float(d.quality(int(k)))


def trial(part):
    j=int(part)
    rows=[bounds(i/1000) for i in range(10*j,min(10*j+10,1001))]
    old=one_side(1/3)
    same(old["achieved"],2*(1+4/sqrt(3))/3)
    for row in rows:
        if row["gap"] < -1e-8:
            raise ArithmeticError("outer bound failed")
    return dict(grid=rows if j in (33,40,47,50) else None,
                best=max(rows,key=lambda r:r["gap"]),strength=j/100,paths=paths(j/100),
                positive=[i for i in range(10*j,min(10*j+10,1001)) if rows[i-10*j]["gap"]>1e-10],
                best_by_error={k:max(rows,key=lambda r:r["kept"]*quality(k)-r["edge"]) for k in CAL})


def review(rows):
    wins=[i for p in PARTS for i in rows[p]["positive"]]
    best=max((r["best"] for r in rows.values()),key=lambda r:r["gap"])
    choices={}
    for k in CAL:
        def margin(r):
            return r["kept"]*quality(k)-r["edge"]
        win=max((r["best_by_error"][k] for r in rows.values()),key=margin)
        choices[k]=dict(w=win["w"],margin=margin(win))
    return dict(flags=[],best=best,first=wins[0],last=wins[-1],hits=len(wins),
                by_error=choices,fixed=rows["80"]["paths"],simple=rows["40"]["grid"][0],
                one_side=one_side(1/3))


if __name__=="__main__":
    print(review({p:trial(p) for p in PARTS}))
