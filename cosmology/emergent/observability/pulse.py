"""Contrast the two visible directional signals after a power-preserving rotation."""
import json
import sys
import unittest
from itertools import combinations
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import stream, vector

AREA=stream.AREA
RECIPE="observability-pulse-run"
STATES=tuple(range(9))+tuple(range(-1,-8,-1))
GRIDS=("a512","a1024","a2048","w2048","f128")
SIGNS={"plus":1,"minus":-1,"zero":0}
W=np.sin(.85)/np.cos(.85/2)
TIMES=np.array([1/512,1/256])


def current(sign):
    return 2*W**2*np.sin(sign*np.pi/12)


def coefficient(j,sign):
    p=abs(j)/8
    return 2j*current(sign)*p*(p+1j*np.sign(j)*np.sqrt(p*(1-p)))/3


def start(j,sign,n,box):
    x=np.arange(-n*box,n*box)/n
    w=np.sin(.85)/np.cosh(x*np.sin(.85)-.425j)
    c=vector.mix(abs(j)/8)
    if j<0:
        c=c.conj()
    b=sign*np.pi/24
    u,v=np.cos(b)*w+np.sin(b)*w.conj(),np.cos(b)*w.conj()-np.sin(b)*w
    return x,np.stack([u,v])[:,None,:]*c[None,:,None]


def evolve(j,sign,grid,lam):
    n=int(grid[1:])
    x,z=start(j,sign,n,48 if grid[0]=="w" else 32)
    i=len(x)//2
    m=np.ones_like(x)
    spectral=grid[0]=="f"
    k=2*np.pi*np.fft.fftfreq(len(x),1/n)
    if not spectral:
        # Keep characteristic ports contiguous in space-major storage.
        z=np.ascontiguousarray(z.transpose(2,1,0).reshape(len(x),4))
    taps=[]
    drift=0.
    dt=1/512
    for t in range(3):
        if t and spectral:
            def rhs(a):
                return vector.rhs(a,k,m,lam)
            a=rhs(z)
            b=rhs(z+dt*a/2)
            c=rhs(z+dt*b/2)
            d=rhs(z+dt*c)
            z+=dt/6*(a+2*b+2*c+d)
        elif t:
            stream.evolve(z,m,n,n//512,0,lam)
        drift=max(drift,float(abs(np.sum(abs(z)**2)/n-3.4)))
        taps.append(z[:,:,i].sum(axis=1) if spectral else z[i].reshape(2,2).sum(axis=0))
    taps=np.array(taps)
    amp=abs(taps)
    if np.min(amp)==0.:
        raise ArithmeticError("dark port")
    phase=np.unwrap(np.angle(taps),axis=0)
    log=np.log(amp/amp[0])+1j*(phase-phase[0])
    Z=log[1:,0]-log[1:,1]
    return dict(Z=np.stack([Z.real,Z.imag],axis=1).tolist(),drift=drift,
                weakest=float(np.min(amp/amp[0])),initial=amp[0].tolist())


def trial(key):
    sense,grid=key.split("_")
    active={str(j):evolve(j,SIGNS[sense],grid,1/3) for j in STATES}
    off={} if sense=="zero" else {str(j):evolve(j,SIGNS[sense],grid,0.) for j in (0,-4,4,8)}
    return dict(active=active,off=off)


def classify(error,allowance,limit):
    return "pass" if error+allowance<=limit else ("miss" if error-allowance>limit else "open")


def distinguish(value,allowance):
    return "pass" if value-allowance>2.e-6 else ("miss" if value+allowance<=2.e-6 else "open")


def score(rows,side,group,flags):
    signed=SIGNS[side]
    data={g:rows[side+"_"+g][group] for g in GRIDS}
    def delta(j,g):
        t=data[g]
        a=np.array(t[j]["Z"])-t["0"]["Z"]
        return a[:,0]+1j*a[:,1]
    estimates,records={},{}
    for name in data["a512"]:
        a,b,c,w,f=[delta(name,g) for g in GRIDS]
        U=4*np.maximum.reduce([abs(c-b),abs(c-w),abs(c-f)])+2.e-12
        changes=[float(max(abs(a-b))),float(max(abs(c-b)))]
        good=changes[1]<changes[0] or max(changes)<=2e-12
        if not good:
            flags.append(side+" "+group+" "+name+" refinement")
        target=coefficient(int(name),signed) if group=="active" else 0j
        bound=.05*abs(target)*TIMES if target!=0 else np.full(2,1.e-8)
        error=abs(c-target*TIMES)
        scores=[classify(x,y,z) if good else "open" for x,y,z in zip(error,U,bound)]
        if any(s!="pass" for s in scores):
            flags.append(side+" "+group+" "+name+" contrast")
        estimates[name]=(c[-1],float(U[-1]),good)
        records[name]=dict(signed=np.stack([c.real,c.imag],axis=1).tolist(),changes=changes,
            allowance=U.tolist(),error=error.tolist(),target=[float(target.real),float(target.imag)],
            relative=(error/(abs(target)*TIMES)).tolist() if target!=0 else None,scores=scores)
    out=dict(records=records,worst=max(float(max(d["error"])) for d in records.values()))
    if signed and group=="active":
        pairs=[]
        for i,j in combinations(estimates,2):
            z,u,g=estimates[i]
            w,v,h=estimates[j]
            gap=float(max(abs((z-w).real),abs((z-w).imag)))
            test=distinguish(gap,u+v) if g and h else "open"
            pairs.append(dict(i=i,j=j,gap=gap,U=u+v,lower=gap-u-v,result=test))
            if test!="pass":
                flags.append(side+" "+i+" "+j+" separation")
        out.update(pairs=pairs,closest=min(pairs,key=lambda d:d["lower"]),
            resolved=sum(d["result"]=="pass" for d in pairs),
            largest_relative=max(max(d["relative"]) for d in records.values() if d["relative"]))
    return out


if __name__=="__main__":
    path=AREA.parents[2]/"rip_queue"/"recipes"/(RECIPE+".json")
    grid=dict(part=json.loads(path.read_bytes())["parameters"]["part"]["choices"])
    sources={**{k:sha(AREA/k) for k in ("pulse.py","test_pulse.py","pulse-forecast.md",
        "public_pulse_push.json","vector.py","stream.py","hidden-state.md")},"recipe":sha(path)}
    if len(sys.argv)>1:
        key=sys.argv[1]
        try:
            row=trial(key)
            json.dumps(row,allow_nan=False)
        except (ValueError,ArithmeticError) as err:
            row=dict(lost=str(err))
        evidence("reading",dict(parameters=dict(part=key),sources=sources,row=row))
        verdict("gap" if "lost" in row else "diagnostic")
    else:
        jobs,inputs=collect(RECIPE,grid,lambda v:v["sources"]==sources)
        rows={k:jobs[k,]["row"] for k in grid["part"]}
        quality,panels,flags={},{},[]
        for key,row in rows.items():
            if "lost" in row:
                flags.append(key+" lost")
                quality[key]=row
                continue
            all_trials=[v for part in row.values() for v in part.values()]
            q=dict(drift=max(v["drift"] for v in all_trials),tap=min(v["weakest"] for v in all_trials))
            quality[key]=q
            if q["drift"]>=1.e-8 or q["tap"]<=.1:
                flags.append(key+" drift or tap")
        for side in SIGNS:
            if any(k.startswith(side+"_") for k in flags):
                continue
            panels[side]=dict(active=score(rows,side,"active",flags))
            if side!="zero":
                panels[side]["off"]=score(rows,side,"off",flags)
        tests=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromNames(
            [__package__+".test_"+k for k in ("pulse","stream","vector")]))
        if not tests.wasSuccessful():
            flags.append("tests")
        evidence("summary",dict(sources=sources,inputs=inputs,tests=tests.testsRun,flags=flags,
            failures=[str(v[0]) for v in tests.failures+tests.errors],quality=quality,panels=panels))
        verdict("gap" if flags else "diagnostic")
