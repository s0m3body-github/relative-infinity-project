"""Foletto et al. Table IV. Keep different stopping experiments separate."""
from csv import DictReader
from itertools import product
from math import atan, cos, hypot, pi, sin, tan
from pathlib import Path
from ..exchange import kraus,d

PARTS=[str(i) for i in range(128)]
FIELDS=("S","W")


def angle(x):
    if not x:
        return None
    if "pi" in x:
        return (-1 if x.startswith("-") else 1)*pi/int(x[-1])
    return float(x)


with Path(__file__).with_name("foletto.csv").open() as stream:
    DATA={r["path"]:{k:angle(v) for k,v in r.items() if k!="path"} for r in DictReader(stream)}


def ideal(path):
    # Separate calculation from the Schmidt recursion of Table III.
    s=.34
    c=1. if path=="start" else sin(2*s)
    if len(path)==4:
        if path[2]=="X":
            c*=sin(2*.19)
        else:
            c=sin(2*atan(tan(.19)*tan(s)**(1 if path[-1]=="+" else -1)))
    return 2*cos(2*DATA[path]["mu"])*hypot(1.,c),-c


def rot(a):
    return cos(a),-sin(a),sin(a),cos(a)


def dot(a,b):
    return sum(u*v for u,v in zip(a,b))


def model(path,source=False,relative=True,offset=(0.,)*7):
    m1,m2,al,be,th,vz,vx=offset
    M={"start":.34+m1,2:.19+m2,4:0.}
    def strength(key):
        return M["start" if key=="start" else len(key)]
    left=d.I
    beta=0.
    if path!="start":
        for i in range(0,len(path),2):
            row=DATA[path[:i+2]]
            k=kraus(cos(2*strength(path[:i] or "start")),1 if path[i+1]=="+" else -1,
                    d.Z if path[i]=="Z" else d.X)
            rounded=i==2 and path[2]=="X"
            left=d.mul(rot(-row["alpha"]-(al if rounded else 0.)),d.mul(k,left))
            beta=(beta if relative else 0.)+row["beta"]+(be if rounded else 0.)
    # Matrices index Alice by row and Bob by column. Bob undoes his
    # accumulated rotation only at the selected stop. Its transpose acts here.
    t=DATA[path]["theta"]+(th if path!="start" else 0.)
    z=x=norm=0.
    for i,j in product((0,1),repeat=2):
        p,q=((.01-vz)/2,(.02-vx)/2) if source else (0.,0.)
        weight=(p if i else 1-p)*(q if j else 1-q)/2
        error=d.mul(d.Z if j else d.I,d.X if i else d.I)
        state=d.mul(left,d.mul(error,rot(beta)))
        norm+=weight*dot(state,state)
        def pair(a):
            return weight*dot(state,d.mul(a,d.mul(state,a)))
        z+=pair(d.Z)
        x+=pair(d.X)
    z,x=z/norm,x/norm
    return dict(S=2*cos(2*strength(path))*(sin(t)*z+cos(t)*x),
                W=1-z-x,ZZ=z,XX=x,prob=norm)


def pair(path):
    r=DATA[path]
    s,w,t=r["S"],r["W"],r["theta"]
    lo,hi=2*(cos(t)-w*sin(t)),2*(sin(t)-w*cos(t))
    return dict(low=lo,high=hi,below=lo-s,above=s-hi,
                errors=max(0.,(s-hi)/(r["dS"]+2*cos(t)*r["dW"]),
                           (lo-s)/(r["dS"]+2*sin(t)*r["dW"])))


def trial(part):
    shift=tuple(.005 if int(part)&(1<<j) else -.005 for j in range(7))
    return {path:{k:m[k] for k in FIELDS if row[k] is not None}
            for path,row in DATA.items() for m in [model(path,True,offset=shift)]}


def review(rows):
    results={}
    for path,row in DATA.items():
        a=model(path)
        v=model(path,True)
        wrong=model(path,relative=False)
        z=dict(ideal=dict(zip(FIELDS,ideal(path))),plates=a,source=v,absolute=wrong)
        if all(row[k] is not None for k in FIELDS):
            z["common"]=pair(path)
        for k in FIELDS:
            if row[k] is None:
                continue
            values=[r[path][k] for r in rows.values()]
            lo,hi=min(values),max(values)
            s,e=row[k],row["d"+k]
            z[k]=dict(observed=s,error=e,printed=row[k+"0"]-s,ideal=z["ideal"][k]-s,
                      plates=a[k]-s,source=v[k]-s,absolute=wrong[k]-s,
                      corners=[lo,hi],miss=max(0.,lo-s,s-hi))
        results[path]=z
    readings=[v[k] for v in results.values() for k in FIELDS if k in v]
    two={m:sum(abs(z[m])<=2*z["error"]+1e-12 for z in readings)
         for m in ("printed","ideal","plates","source","absolute","miss")}
    comparisons={}
    for axis,tail in product("ZX",("","Z+","Z-","X+","X-")):
        p,m=axis+"+"+tail,axis+"-"+tail
        for k in FIELDS:
            if DATA[p][k] is None:
                continue
            delta=DATA[p][k]-DATA[m][k]
            errors=DATA[p]["d"+k]+DATA[m]["d"+k]
            comparisons[axis+":"+tail+":"+k]=dict(plus_minus=delta,width=2*errors,
                remaining=abs(delta)-2*errors-.01,source=results[p]["source"][k]-results[m]["source"][k])
    return dict(flags=[],observed=len(readings),within_two=two,
                asymmetric=comparisons,results=results)
