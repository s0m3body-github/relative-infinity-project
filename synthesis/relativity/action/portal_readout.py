"""Differences in arrival estimates for the same pulse integration, in microseconds."""
import sys, json, hashlib, unittest
from datetime import datetime
from decimal import Decimal
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from rip_queue.science import evidence, verdict

ROOT=Path(__file__).parent/"portal"
OBS=json.loads((ROOT/"observations.json").read_text())
DISABLED="2019-03-08-04:51:01"
AVAILABLE=[r for r in OBS if r["utc"] != DISABLED]
RHO=(0., .5, .9, .99)


def error(a,b,rho):
    return np.sqrt((a-b)**2+2*(1-rho)*a*b)


def score(freq,y,s):
    x=1e6/freq**2
    x=x-x.mean()
    X=np.column_stack([np.ones(len(x)),x,x*x])
    Z=X/s[:,None]
    Y=y/s
    folds=np.array_split(np.argsort(freq),4)
    def fit(mask,k):
        m=Z[mask,:k]
        beta,_,rank,_=np.linalg.lstsq(m,Y[mask],rcond=None)
        if rank!=k:
            raise ValueError("unidentifiable contrast")
        return beta,np.linalg.inv(m.T@m)
    out=[]
    for k in (1,2,3):
        total=0.
        for test in folds:
            train=np.ones(len(y),bool)
            train[test]=False
            b,c=fit(train,k)
            h=Z[test,:k]
            diff=Y[test]-h@b
            v=np.eye(len(test))+h@c@h.T
            total+=float(diff@np.linalg.solve(v,diff)+np.linalg.slogdet(v)[1])
        out.append(total)
    b,c=fit(slice(None),2)
    return dict(holdout=out,coefficient_us=b.tolist(),sigma_us=np.sqrt(np.diag(c)).tolist(),
                signed_us=y.tolist(),errors_us=s.tolist())


def read(f,n,rec):
    rows={}
    start=(datetime.strptime(rec["utc"],"%Y-%m-%d-%H:%M:%S")-datetime(1858,11,17)).total_seconds()/86400
    lines=f.read(n).decode().splitlines()
    if not lines or lines[0].strip()!="FORMAT 1":
        raise ValueError("unknown timing format")
    for line in lines[1:]:
        a=line.split()
        if not a or a[0] in ("C","#"):continue
        if a[4].lower()!="meerkat" or "J1757-1854" not in a[0]:
            raise ValueError("source or telescope")
        i=(int(a[a.index("-subint")+1]),int(a[a.index("-chan")+1]))
        hz,t,s=float(a[1]),Decimal(a[2]),float(a[3])
        if i in rows or not (hz>0 and s>0 and -5<(float(t)-start)*86400<float(rec["seconds"])+5):
            raise ValueError("duplicate or invalid reading")
        rows[i]=(hz,t,s)
    if not rows: raise ValueError("missing readings")
    return rows


def trial(index):
    r=AVAILABLE[index]
    z=ROOT/("J1757-1854_"+r["utc"].replace(":","_")+"_"+r["url"].rstrip("/").split("/")[-1]+"_toas.zip")
    with ZipFile(z) as f:
        names=f.namelist()
        if len(set(names))!=len(names) or f.testzip():raise ValueError("damaged archive")
        records={}
        for n in names:
            if not n.endswith(".tim"):continue
            key=n.split("/")[-2]
            if key in records or not any(p.endswith(".par") and p.rsplit("/",1)[0]==n.rsplit("/",1)[0] for p in names):
                raise ValueError("ambiguous reduction")
            records[key]=read(f,n,r)
        details={k:dict(rows=len(v),subints=len({i[0] for i in v}),channels=len({i[1] for i in v}))
                 for k,v in records.items()}
    comparisons={}
    for left,right in combinations(sorted(records),2):
        a,b=records[left],records[right]
        keys=sorted(i for i in a.keys() & b.keys() if a[i][0]==b[i][0])
        entry=dict(matched=len(keys),left=len(a),right=len(b))
        comparisons[left+" minus "+right]=entry
        if len(keys)<12 or len({i[0] for i in keys})!=1:continue
        freq=np.array([a[i][0] for i in keys])
        y=np.array([float((a[i][1]-b[i][1])*86400000000) for i in keys])
        sa,sb=[np.array([v[i][2] for i in keys]) for v in (a,b)]
        entry.update(frequencies_MHz=freq.tolist(),cycle_warning=bool(np.max(abs(y))>10000),
                     trials={str(rho):score(freq,y,error(sa,sb,rho)) for rho in RHO})
    if not records: raise ValueError("no timing files")
    return dict(index=index,utc=r["utc"],visit=r["visit"],band=r["band"],file=z.name,
                sha256=hashlib.sha256(z.read_bytes()).hexdigest(),members=names,
                reductions=details,comparisons=comparisons)


def reduce(packets):
    if len(AVAILABLE)!=35 or len(packets)!=35:raise ValueError("missing archives")
    inventory={}
    totals={}
    for params,files in packets:
        q=files["portal.json"]
        i=params["index"]
        if q["index"]!=i or q["utc"]!=AVAILABLE[i]["utc"] or i in inventory:raise ValueError("recording")
        inventory[i]={k:v for k,v in q.items() if k not in ("comparisons","members")}
        inventory[i]["templates"]=[n for n in q["members"] if n.endswith(".std")]
        for pair,r in q["comparisons"].items():
            for rho,m in r.get("trials",{}).items():
                label="/".join([q["band"],"extra" if q["visit"]=="unmatched" else "matched",pair,rho])
                cell=totals.setdefault(label,dict(records=0,warnings=0,scores=[0.]*3))
                cell["records"]+=1
                cell["warnings"]+=int(r["cycle_warning"])
                cell["scores"]=[x+y for x,y in zip(cell["scores"],m["holdout"])]
    return dict(inventory=[inventory[k] for k in range(35)],unavailable=DISABLED,
                matched_visits=sorted({r["visit"] for r in AVAILABLE if r["visit"]!="unmatched"}),
                holdout_order=["constant","inverse_square","inverse_square_and_fourth"],scores=totals)


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("portal-readout")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        from . import test_portal
        if not unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromModule(test_portal)).wasSuccessful():
            raise ValueError("contrast check")
        evidence("portal",trial(int(sys.argv[1])))
    verdict("diagnostic")
