"""Printed pairs are primary. The two figure series retain their own readout errors."""
import csv
from itertools import product
from math import cos, sin, sqrt, hypot, radians, pi
from pathlib import Path
from .exchange import B, limits


def load(name):
    with Path(__file__).with_name(name).open() as f:
        return list(csv.DictReader(f))


NUM = load("photons.csv")
FIG = load("figure.csv")
PARTS = [str(i) for i in range(len(NUM)+len(FIG))]


def ideal(paper,t):
    if paper=="Schiavon":
        return B*sin(t)**2,sqrt(2)*(1+cos(t))
    if paper=="Hu":
        return B*cos(2*radians(t)),sqrt(2)*(1+sin(2*radians(t)))
    if paper=="Feng":
        f=sqrt(1-t*t)
        if t<=.8:
            return B*t,sqrt(2)*(1+f)
        def pair(angle):
            u,v=cos(angle),sin(angle)
            return 2*t*(u+v),2*hypot(u*u+f*v*v, v*v+f*u*u)
        lo,hi=0.,pi/4
        for _ in range(60):
            mid=(lo+hi)/2
            a,b=pair(mid)
            if a>b:
                hi=mid
            else:
                lo=mid
        return pair((lo+hi)/2)
    if paper not in ("X12","X13"):
        raise ValueError(paper)
    phi,theta=radians(75 if paper=="X12" else 71.57),radians(18.43)
    c1=(2*(cos(phi)+sin(phi)),2*sin(phi))
    other=(0.,B) if paper=="X12" else (2*cos(theta),sin(theta)+2*cos(theta))
    return tuple(t*x+(1-t)*y for x,y in zip(c1,other))


def digit(row):
    t=float(row["setting"])
    if row["paper"]=="Hu":
        x=30*(float(row["x"])-89.123606)/(260.596058-89.123606)
        y0,y1,base,dy,cap,tick=441.290224,353.642826,1.5,1.,.01,.01
    else:
        x=(float(row["x"])-140)/(1924-140)
        y0,y1,base,dy,cap,tick=1233.,501.,0.,2.,8. if t>=.96 else 5.,1.
    def axis(y,i=0,j=0):
        return base+dy*(y0+i*tick-y)/(y0+i*tick-y1-j*tick)
    def read(which):
        lower,upper=[float(row[which+"_"+k]) for k in ("bottom","top")]
        if lower<upper:
            raise ValueError("cap order")
        m=axis((lower+upper)/2)
        s=(axis(upper)-axis(lower))/2
        corners=[(axis(lower+i*cap,a,b),axis(upper+j*cap,a,b))
                 for i,j,a,b in product((-1,1),repeat=4)]
        u=max(abs((a+b)/2-m) for a,b in corners)
        v=max(abs((b-a)/2) for a,b in corners)
        return dict(value=m,read_error=u,s=s,max_s=v)
    p=[read(k) for k in ("early","late")]
    duplicate_ok=None
    if row["duplicate"]:
        z=next(r for r in NUM if r["id"]==row["duplicate"])
        duplicate_ok=all(abs(float(z[k])-v["value"])<=v["read_error"]+10**(-len(z[k].split(".")[1]))/2
                         for k,v in zip(("first","second"),p))
    return dict(x=x,read=p,duplicate=row["duplicate"],duplicate_ok=duplicate_ok)


def weighted(w,claim,data,err,offset):
    edge=limits(.5,w)
    z=w*data[0]+(1-w)*data[1]
    eps=w*offset[0]+(1-w)*offset[1]
    low,high=abs(w*err[0]-(1-w)*err[1]),w*err[0]+(1-w)*err[1]
    margin=z-edge[claim]
    return dict(value=z,edge=edge[claim],margin=margin,above=margin>0,
                error_min=low,error_max=high,reading=eps,minus_one=margin-high-eps,
                minus_two=margin-2*high-eps,above_two=margin-2*high-eps>0,
                lower_share=max(0.,margin)/(edge["kept"]-edge[claim]),
                exception=max(0.,margin)/(4-edge[claim]))


def trial(part):
    j=int(part)
    if j<len(NUM):
        r=NUM[j]
        read=None
        data=[float(r[k]) for k in ("first","second")]
        err=[float(r[k+"_error"]) for k in ("first","second")]
        offset=[0.,0.]
        paper=r["id"] if r["paper"]=="Xiao" else r["paper"]
        delta=float(r["control_error"] or 0)
    else:
        r=FIG[j-len(NUM)]
        read=digit(r)
        data,err,offset=([s[k] for s in read["read"]] for k in ("value","max_s","read_error"))
        paper=r["paper"]
        delta=0.
    t=float(r["setting"])
    target=ideal(paper,t)
    residual=[a-b for a,b in zip(target,data)]
    shift=[max(abs(ideal(paper,t+i*delta)[k]-target[k]) for i in (-1,1)) for k in range(2)]
    return dict(id=r.get("id",paper+"-"+r["setting"]),setting=t,observed=data,error=err,figure=read,
                ideal=target,control_shift=shift,residual=residual,
                alternative=ideal(paper,2.) if read and paper=="Hu" and t==4 else None,
                primary=weighted(1/3,"split",data,err,offset),
                equal=weighted(.5,"split",data,err,offset),
                strong=weighted(.47,"broad",data,err,offset))


def review(rows):
    a=[rows[p] for p in PARTS]
    def report(group):
        return {key:{k:[r["id"] for r in group if r[key][k]] for k in ("above","above_two")}
                for key in ("primary","equal","strong")}
    f=[r for r in a if r["figure"]]
    return dict(flags=[r["id"] for r in f if r["figure"]["duplicate_ok"] is False],
                printed=report(a[:len(NUM)]),other_symbols=report([r for r in f if not r["figure"]["duplicate"]]),
                first_hu=f[0],primary={r["id"]:r["primary"] for r in a[:len(NUM)]})


if __name__=="__main__":
    print(review({p:trial(p) for p in PARTS}))
