"""A gain sensitivity for the separate settings of the measured photon histories."""
from itertools import product
from math import cos,sin
from .. import source as s
from ..optics import DATA,model,d

SHIFTS=list(product((-.005,0.,.005),repeat=4))
PARTS=list(map(str,range(len(SHIFTS))))
ZERO=(0.,)*4


def entries():
    for path,row in DATA.items():
        for k in ("S","W"):
            if row[k] is not None:
                yield path+" "+k,path,k


def shift(path,z):
    # The previous source code multiplies angle offsets by the outcome.
    al,be=(z[:2] if path.endswith("+") else [-a for a in z[2:]])
    return (0.,0.,al,be,0.,0.,0.)


def change(t,g):
    return (g*(1+t)-(1-t))/(g*(1+t)+(1-t))


def products(path,k,z):
    al,be=z[:2] if path.endswith("+") else z[2:]
    x=model(path,True,offset=(0.,0.,al,be,0.,0.,0.))
    if k=="W":
        return x["ZZ"],x["XX"]
    row=DATA[path]
    # At every stop with a measured CHSH all preceding rotations are
    # permutations of Z,X up to signs. The calibrated state is diagonal
    # in the corrected correlation axes, so both cross terms vanish.
    assert path[2:3]!="X"
    a=cos(2*row["mu"])
    return (a*sin(row["theta"])*x["ZZ"],)*2+(a*cos(row["theta"])*x["XX"],)*2


def band(path,k):
    row=DATA[path]
    y=row[k] if k=="S" else 1-row[k]
    w=2*row["d"+k]+.005
    return y-w,y+w


def fit(path,k,z):
    values=products(path,k,z)
    lo,hi=band(path,k)
    goal=min(max(sum(values),lo),hi)
    left,right=1/16,16.
    for _ in range(52):
        q=(left+right)/2
        if sum(change(t,q) for t in values)<goal:
            left=q
        else:
            right=q
    result=sum(change(t,q) for t in values)
    s.same(goal,result)
    return dict(raw=sum(values),band=[lo,hi],positive_ratio=q,ratio=max(q,1/q),adjusted=result)


def check(g,fixed,z):
    # Jensen on each measured sum before multiplying by the path probability.
    rows=s.constraints(s.ZERO,2.,fixed)
    for name,path,k in entries():
        a=s.filters(path,shift(path,z))
        p=a["prob"]
        l,h=band(path,k)
        n=4 if k=="S" else 2
        lo=n*change(l/n,1/g)
        hi=n*change(h/n,g)
        if k=="W":
            lo,hi=1-hi,1-lo
        rows[name+" high"]=d.linear(1.,a[k],-hi,p)
        rows[name+" low"]=d.linear(-1.,a[k],lo,p)
    return s.certificate(rows)


def lower(fixed,z):
    left,right=1.,1.5
    best=check(1.,fixed,z)
    assert best["margin"]>1e-8
    for _ in range(16):
        g=(left+right)/2
        cert=check(g,fixed,z)
        if cert["margin"]>1e-8:
            best,left=cert,g
        else:
            right=g
    return dict(ratio=left,weights=best["weights"],margin=best["margin"])


def scan(z):
    table={name:fit(path,k,z) for name,path,k in entries()}
    worst=max(table,key=lambda k:table[k]["ratio"])
    return dict(fixed=lower(True,z),free=lower(False,z),fit=table[worst]["ratio"],label=worst,
                table=table)


def trial(part):
    item=scan(SHIFTS[int(part)])
    if SHIFTS[int(part)]!=ZERO:
        item.pop("table")
    return item


def review(rows):
    z=rows[str(SHIFTS.index(ZERO))]
    return dict(flags=[],points=len(rows),fixed=z["fixed"],free=z["free"],
                fit=z["fit"],limiting=z["label"],record=z["table"][z["label"]],
                bounds={k:min(v[k]["ratio"] for v in rows.values()) for k in ("fixed","free")},
                fit_range=[f(v["fit"] for v in rows.values()) for f in (min,max)],
                limiting_set=sorted({v["label"] for v in rows.values()}))
