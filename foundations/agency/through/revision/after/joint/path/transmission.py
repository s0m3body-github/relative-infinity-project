"""What would purely local setting-dependent transmission have to do?"""
from itertools import product
from math import cos,sin
from . import imbalance as m
from ..optics import DATA,d,dot,kraus,rot
from ..circle import same

PARTS=m.PARTS
MODES=("joint","alice","bob","both")
SIGNS=tuple(product((-1,1),repeat=2))


def distributions(path,k,z):
    row=DATA[path]
    L,B=d.I,d.I
    history="" if path=="start" else path
    for i in range(0,len(history),2):
        j=DATA[path[:i+2]]
        sign=1 if path[i+1]=="+" else -1
        D=d.Z if path[i]=="Z" else d.X
        h=kraus(cos(2*(.34 if i==0 else .19)),sign,D)
        a,b=(z[:2] if sign>0 else z[2:]) if i==2 and path[2]=="X" else (0.,0.)
        L=d.mul(rot(-j["alpha"]-a),d.mul(h,L))
        B=d.mul(B,rot(j["beta"]+b))
    # Row and column indices label the two particles. Include both noise flips.
    states=[]
    for i,j in product((0,1),repeat=2):
        w=(.005 if i else .995)*(.01 if j else .99)
        error=d.mul(d.Z if j else d.I,d.X if i else d.I)
        states.append((w,d.mul(L,d.mul(error,B))))
    norm=sum(w*dot(M,M) for w,M in states)
    out=[]
    for i,j in (product((0,1),repeat=2) if k=="S" else ((0,0),(1,1))):
        x=(d.Z,d.X)[i]
        y=(d.linear(sin(row["theta"]),d.Z,(-1)**j*cos(row["theta"]),d.X)
           if k=="S" else x)
        p=[]
        for a,b in SIGNS:
            left=kraus(cos(2*row["mu"]) if k=="S" else 1.,a,x)
            # Relabel the last CHSH setting pair to include its minus sign.
            right=d.proj(-b if i*j and k=="S" else b,y)
            values=[(w,d.mul(left,d.mul(M,right))) for w,M in states]
            p.append(sum(w*dot(N,N) for w,N in values)/norm)
        same(sum(p),1.)
        out.append(p)
    return out


def correlate(p,a,b):
    v=[p[0],p[1]*b,p[2]*a,p[3]*a*b]
    return (v[0]-v[1]-v[2]+v[3])/sum(v)


def unrestricted(row,side):
    # Conditioning on a single local sign is the infinite-contrast limit.
    def limits(p):
        a,b,c,d=p
        if side=="alice":
            return ((a-b)/(a+b),(d-c)/(d+c))
        return ((a-c)/(a+c),(d-b)/(d+b))
    return [sum(f(limits(p)) for p in row) for f in (min,max)]


def solve(path,k,z):
    row=distributions(path,k,z)
    u=[correlate(p,1.,1.) for p in row]
    same(u,m.products(path,k,z))
    lo,hi=m.band(path,k)
    def ratio(mode):
        if mode!="both":
            lower,upper=unrestricted(row,mode)
            if lower>hi or upper<lo:
                return None
        if lo<=sum(u)<=hi:
            return 1.
        def allowed(g):
            q=(g,1/g)
            pairs=list(product(q if mode!="bob" else (1.,),q if mode!="alice" else (1.,)))
            f=min if sum(u)>hi else max
            t=sum(f(correlate(p,a,b) for a,b in pairs) for p in row)
            return t<=hi if sum(u)>hi else t>=lo
        # Search the inverse ratio to cover arbitrarily large finite gains.
        l,h=0.,1.
        for _ in range(60):
            t=(l+h)/2
            if allowed(1/t):
                l=t
            else:
                h=t
        if not l:
            raise ArithmeticError((path,k,z,mode,"boundary unresolved"))
        return 1/l
    return dict(raw=u,extremes={side:unrestricted(row,side) for side in ("alice","bob")},joint=m.fit(path,k,z)["ratio"],**{mode:ratio(mode) for mode in MODES[1:]})


def trial(part):
    z=m.SHIFTS[int(part)]
    table={name:solve(path,k,z) for name,path,k in m.entries()}
    caps={}
    for mode in MODES:
        worst=max(table,key=lambda name:table[name][mode] or float("inf"))
        caps[mode]=dict(worst=worst,ratio=table[worst][mode])
    return dict(caps=caps,**(dict(table=table) if z==m.ZERO else {}))


def review(rows):
    z=rows[str(m.SHIFTS.index(m.ZERO))]
    return dict(flags=[],points=len(rows),nominal=z["caps"],
                free_angles={mode:min((v["caps"][mode]["ratio"] for v in rows.values()
                                      if v["caps"][mode]["ratio"] is not None),default=None)
                             for mode in MODES},example=z["table"]["X-Z- W"])
