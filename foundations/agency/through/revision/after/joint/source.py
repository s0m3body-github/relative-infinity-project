"""Can a different input state explain the discrepancies on identical plates?"""
from itertools import product
from math import cos,sin
from .optics import DATA,rot,d,kraus,dot
from .circle import same

ZERO=(0.,)*7
PARTS=[str(i) for i in range(129)]
OPS=(d.I,d.Z,d.X)


def trans(a):
    return a[0],a[2],a[1],a[3]


def filters(path,offset):
    m1,m2,al,be,t2,t3,tx=offset
    mu=(.34+m1,.19+m2,0.)
    left=d.I
    right=d.I
    history="" if path=="start" else path
    for i in range(0,len(history),2):
        j=DATA[history[:i+2]]
        sign=1 if history[i+1]=="+" else -1
        axis=d.Z if history[i]=="Z" else d.X
        K=kraus(cos(2*mu[i//2]),sign,axis)
        rounded=i==2 and history[2]=="X"
        left=d.mul(rot(-j["alpha"]-(sign*al if rounded else 0.)),d.mul(K,left))
        right=d.mul(rot(-j["beta"]-(sign*be if rounded else 0.)),right)
    k=len(history)//2
    t=DATA[path]["theta"]+(0.,t2,tx if history[2:3]=="X" else t3)[k]
    def back(a,m):
        u=d.mul(trans(m),d.mul(a,m))
        return [dot(u,b)/2 for b in OPS]
    def pair(a):
        return [u*v for u,v in product(back(a,left),back(a,right))]
    p,z,x=map(pair,OPS)
    return dict(prob=p,W=[a-b-c for a,b,c in zip(p,z,x)],
                S=d.linear(2*cos(2*mu[k])*sin(t),z,2*cos(2*mu[k])*cos(t),x))


def constraints(offset,errors,calibration,stop=3,omit=None):
    rows={}
    def interval(name,f,p,y,rad):
        rows[name+" high"]=d.linear(1.,f,-y-rad,p)
        rows[name+" low"]=d.linear(-1.,f,y-rad,p)
    for path,row in DATA.items():
        if path!="start" and len(path)//2>=stop:
            continue
        raw=filters(path,offset)
        for k in ("S","W"):
            label=path+" "+k
            if row[k] is not None and label!=omit:
                interval(label,raw[k],raw["prob"],row[k],errors*row["d"+k]+.005)
    basis=[[float(i==j) for j in range(9)] for i in range(9)]
    for i in range(1,9):
        interval(str(i),basis[i],basis[0],0.,1.)
    if calibration:
        for i,k,v in ((4,"ZZ",.99),(8,"XX",.98)):
            interval(k,basis[i],basis[0],v,.005)
    for i,j,R,S in product((1,2),(1,2),(-1,1),(-1,1)):
        line=[-1.]+[0.]*8
        line[i*3],line[j],line[3*i+j]=-R,-S,-R*S
        rows[f"pair {i} {j} {R} {S}"]=line
    return rows


def verify(rows,weights):
    assert min(weights.values())>=0
    same(sum(weights.values()),1.)
    c=[sum(w*rows[k][j] for k,w in weights.items()) for j in range(9)]
    return dict(weights=weights,combined=c,margin=c[0]-sum(abs(v) for v in c[1:]))


def certificate(rows):
    # Find nonnegative multipliers. Minimize the largest left-hand side
    # using y_j=1+expectation_j and v=32-max(left). Slacks start basic.
    # Trust only the directly reconstructed separation, never solver status.
    n=len(rows)
    mat=[list(f[1:])+[1.]+[float(i==j) for j in range(n)]+[32.-f[0]+sum(f[1:])]
         for i,f in enumerate(rows.values())]
    mat.append([0.]*8+[-1.]+[0.]*(n+1))
    basic=list(range(9,n+9))
    for _ in range(600):
        j=next((k for k,x in enumerate(mat[-1][:-1]) if x< -1e-10),None)
        if j is None:
            break
        _,_,i=min((r[-1]/r[j],basic[l],l) for l,r in enumerate(mat[:-1]) if r[j]>1e-10)
        pivot=[x/mat[i][j] for x in mat[i]]
        for k,r in enumerate(mat):
            if k!=i and abs(r[j])>1e-15:
                a=r[j]
                mat[k]=[x-a*y for x,y in zip(r,pivot)]
        mat[i]=pivot
        basic[i]=j
    else:
        raise ArithmeticError("pivot limit")
    keep={k:v for k,v in zip(rows,mat[-1][9:-1]) if v>1e-9}
    total=sum(keep.values())
    return verify(rows,{k:v/total for k,v in keep.items()})


def audit(offset,errors,calibration,stop=3,omit=None):
    return certificate(constraints(offset,errors,calibration,stop,omit))


def shifts(i):
    return ZERO if i==128 else tuple(.005 if i&(1<<k) else -.005 for k in range(7))


def trial(part):
    shift=shifts(int(part))
    return {key:audit(shift,2.,cal) for key,cal in (("fixed",True),("free",False))}


def review(rows):
    z=rows["128"]
    counts={}
    for key in z:
        a=[row[key]["margin"] for i,row in rows.items() if i!="128"]
        counts[key]=dict(excluded=sum(x>1e-8 for x in a),low=min(a),high=max(a))
    stages={k:{str(i):audit(ZERO,2.,k=="fixed",i)["margin"] for i in (1,2,3)} for k in z}
    deleted={k:{path+" "+n:audit(ZERO,2.,k=="fixed",omit=path+" "+n)["margin"]
             for path,r in DATA.items() for n in ("S","W") if r[n] is not None} for k in z}
    wider={k:{str(i):audit(ZERO,i,k=="fixed")["margin"] for i in (1,3,4,5)} for k in z}
    return dict(flags=[],nominal=z,corners=counts,stages=stages,wider=wider,deleted=deleted)
