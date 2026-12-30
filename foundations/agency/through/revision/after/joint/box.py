"""Bound the same signed combination on continuous ranges of settings."""
from itertools import product
from . import source as s

PARTS=[str(i) for i in range(128)]
AXES=range(6)
LIMIT=8


def initial(i):
    idx=(i//16,(i//2)%8,i%2,0,0,0)
    half=tuple(.005/n for n in (8,8,2,1,1,1))
    return tuple(-.005+(2*j+1)*h for j,h in zip(idx,half)),half


def active(label):
    path,name,*_=label.split()
    if path=="start":
        return (0,)
    if path not in s.DATA:
        return ()
    if len(path)==2:
        return (0,1,4)
    if path[2]=="X":
        assert name=="W"
        return (0,1,2,3)
    return (0,1) if name=="W" else (0,1,5)


def bound(center,half):
    # Keep one set of nonnegative multipliers fixed across the box.
    z=s.audit((*center,0.),2.,False)
    weights=z["weights"]
    importance=[0.]*6
    remainder=0.
    for label,w in weights.items():
        involved=active(label)
        a=[half[i] for i in involved]
        remainder+=12*w*(sum(a)**2+sum(t*t for t in a))
        for i in involved:
            importance[i]+=24*w*half[i]*sum(a)
    def shifted(i,e):
        x=list(center)
        x[i]+=e*half[i]
        rows=s.constraints((*x,0.),2.,False)
        return s.verify(rows,weights)["combined"]
    gradients=[]
    for i in AXES:
        g=[(a-b)/2 for a,b in zip(shifted(i,1),shifted(i,-1))]
        gradients.append(g)
        importance[i]+=sum(map(abs,g))
    # Bound each moment by one. Minimize the affine approximation at vertices.
    def lower(signs):
        v=[a+sum(e*g[j] for e,g in zip(signs,gradients)) for j,a in enumerate(z["combined"])]
        return v[0]-sum(map(abs,v[1:]))
    linear=min(lower(signs) for signs in product((-1,1),repeat=6))
    return dict(central=z["margin"],linear=linear,remainder=remainder,lower=linear-remainder,
                split=importance.index(max(importance)),weights=weights)


def trial(part):
    leaves=[]
    pending=[(*initial(int(part)),"")]
    while pending:
        center,half,history=pending.pop()
        z=bound(center,half)
        if z["lower"]>1e-8 or len(history)==LIMIT:
            leaves.append(dict(path=history,center=center,half=half,**z))
            continue
        i=z["split"]
        h=list(half)
        h[i]/=2
        for sign,d in ((1,"+"),(-1,"-")):
            c=list(center)
            c[i]+=sign*h[i]
            pending.append((tuple(c),tuple(h),history+d))
    assert sum(2**(LIMIT-len(v["path"])) for v in leaves)==2**LIMIT
    return dict(leaves=len(leaves),depth=max(len(z["path"]) for z in leaves),
                lowest=min(leaves,key=lambda z:z["lower"]),
                remaining=[z["path"] for z in leaves if z["lower"]<=1e-8],
                unresolved=sum(2**-len(z["path"]) for z in leaves if z["lower"]<=1e-8))


def review(rows):
    return dict(flags=[],initial=len(rows),leaves=sum(z["leaves"] for z in rows.values()),
                depth=max(z["depth"] for z in rows.values()),
                lowest=min((z["lowest"] for z in rows.values()),key=lambda z:z["lower"]),
                remaining=sum(len(z["remaining"]) for z in rows.values()),
                fraction=sum(z["unresolved"] for z in rows.values())/len(rows))
