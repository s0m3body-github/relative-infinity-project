"""Cross-channel forecast of J1906 linear polarization from a withheld sightline."""
import sys
import unittest
import numpy as np
from scipy.optimize import minimize
from rip_queue.science import evidence,verdict
from . import channels as c,poles

STEP=2*np.pi/2048
SPLITS=("even","odd","low","high")
DELAYS={"archive":1/.000241,"plasma":4148.808}
# Bin offsets from an intensity reference. The inflection point is unknown.
GRID=np.arange(-144.,145.,2.)


def direction(alpha,beta,lon):
    # IAU sky position angle. q+i*u is the unit phasor at twice that angle.
    a,z=np.deg2rad([alpha,alpha+beta])
    t=np.sin(z)*np.cos(a)-np.cos(z)*np.sin(a)*np.cos(lon)-1j*np.sin(a)*np.sin(lon)
    return np.exp(2j*np.angle(t))


def miss(data,line):
    # Signed model minus measurement in the normal direction, after profiling amplitude.
    return -(data*line.conj()).imag


def fit(x,train,pair,reverse,separate):
    alpha=(180+pair[1]-pair[0])/2
    angles=[alpha,180-alpha]
    def lines(i,h):
        u=direction(angles[i],pair[i],(x[i]-h)*STEP)
        return u.conj() if reverse else u
    def coefficient(i,h):
        # For a fixed phase, eliminate the shared position angle analytically.
        return ((lines(i,h).conj()*train[i])**2).sum(axis=-1)
    a,b=[coefficient(i,GRID[:,None]) for i in range(2)]
    if separate:
        score=abs(a[:,None]+b)
        j,k=np.unravel_index(score.argmax(),score.shape)
        start=[GRID[j],GRID[k]]
    else:
        start=[GRID[abs(a+b).argmax()]]
    def coeff(h):
        return coefficient(0,h[0])+coefficient(1,h[-1])
    def cost(h):
        return -abs(coeff(h))
    # Refine only inside the selected grid cell and retain that cell as a control.
    bounds=[(max(GRID[0],h-2),min(GRID[-1],h+2)) for h in start]
    opt=minimize(cost,start,bounds=bounds,method="Powell",options={"xtol":1.e-6,"ftol":1.e-11})
    h=opt.x if opt.fun<=cost(start) else start
    phase=np.angle(coeff(h))/2
    return dict(shift=[float(h[0]),float(h[-1])],rotation=float(phase),
                edge=bool(max(abs(np.array(h)))>143.95),success=bool(opt.success),
                grid_gain=float((cost(start)-cost(h))/2)),[np.exp(1j*phase)*lines(i,q)
                                                          for i,q in enumerate([h[0],h[-1]])]


def readings(train,reserve,lines):
    def per_pole(y,w):
        r=miss(y,w)
        delta=1j*w*r
        return [float(r@r),float(delta.real.sum()),float(delta.imag.sum())]
    table=[per_pole(y,w) for y,w in zip(reserve,lines)]
    return dict(loss=sum(r[0] for r in table),by_pole=table,
                train_loss=sum(per_pole(y,w)[0] for y,w in zip(train,lines)))


def forecast(x,train,reserve,pair,reverse,separate):
    info,lines=fit(x,train,pair,reverse,separate)
    return dict(info,**readings(train,reserve,lines))


def partition(f,split):
    k=np.argsort(f)
    if split in ("even","odd"):
        a,b=k[::2],k[1::2]
    else:
        a,b=k[:len(k)//2],k[len(k)//2:]
    if min(len(a),len(b))==0:raise ValueError("unsplittable observation")
    return (a,b) if split in ("even","low") else (b,a)


def prepare(index,split,delay):
    info,f,w,y=c.aligned(index,DELAYS[delay])
    assert info["nbin"]==2048
    groups=partition(f,split)
    data=[c.combine(f[k],w[k],y[:,k],152.3) for k in groups]
    # Choose the alignment from the training intensity alone. BON/ASP are
    # referenced near the main pulse. PUPPI is referenced near the interpulse.
    early=info["BACKEND"]!="PUPPI"
    anchor=490 if early else 165
    train=data[0][0]
    smooth=sum(np.roll(train,j) for j in range(-4,5))
    k=np.arange(anchor-295,anchor+296)%2048
    ref=int(k[smooth[k].argmax()])
    main=ref if early else (ref+1024)%2048
    coordinate=(np.arange(2048)-main+512)%1024-512
    off=abs(coordinate)>320
    noise=[]
    normalized=[]
    for group,(i,l) in zip(groups,data):
        rms=np.std(i[off])
        pol=l-l[off].mean()
        sig=np.std(pol[off])/np.sqrt(2)
        if not (sig>0 and rms>0):raise ValueError("noise calibration")
        noise.append(dict(n=len(group),freq=[float(f[group].min()),float(f[group].max())],
                          sigma_i=float(rms),sigma_l=float(sig),q_u=float(np.std(pol.real[off])/np.std(pol.imag[off]))))
        normalized.append(pol/sig)
    x=[];train=[];reserve=[]
    for centre in (main,main+1024):
        k=np.arange(-225,226)
        bins=(centre+k)%2048
        good=abs(normalized[0][bins])*noise[0]["sigma_l"]>1.5*noise[0]["sigma_i"]
        x.append(k[good].astype(float))
        train.append(normalized[0][bins[good]])
        reserve.append(normalized[1][bins[good]])
    return info,main,noise,x,train,reserve

def run(index,split,delay):
    info,main,noise,x,t,r=prepare(index,split,delay)
    # Blind this date in the impact-angle reduction before looking at its Q/U residuals.
    fold=poles.packet(6+index,"floor")
    assert fold["held"]==[info["mjd"]]
    use=("fixed/alternate","fixed/reference","drift/alternate","drift/reference",
         "fixed/free_rate","drift/free_rate","degree_0","degree_2")
    pairs={name:fold["models"][name]["predicted"][0] for name in use}
    pairs["published"]=poles.view(np.array([info["mjd"]]),[99.41,104.,249.],45.,2.17)[0].tolist()
    selection={name:fold["models"][name]["converged"] for name in use}
    near=56500<=info["mjd"]<57000
    mask=None
    if near:
        pos=fit(x,t,pairs["published"],False,False)[0]["shift"][1]
        mask=abs(x[1]-pos)*360/2048>1.5
    def panel(x,t,r):
        models={}
        for name,pair in pairs.items():
            for separated,tag in [(False,"common"),(True,"split")]:
                models[name+"/"+tag]=forecast(x,t,r,pair,False,separated)
        models["reversed"]=forecast(x,t,r,pairs["fixed/alternate"],True,False)
        phase=np.angle(sum((y*y).sum() for y in t))/2
        models["constant"]=readings(t,r,[np.ones(len(y))*np.exp(1j*phase) for y in r])
        models["constant"].update(success=True,edge=False)
        return dict(models=models,n=[len(q) for q in x])
    full=panel(x,t,r)
    corrected=None
    if mask is not None:
        corrected=panel(*([y[0],y[1][mask]] for y in (x,t,r)))
    # Table S2 cannot resolve the main pulse past 56950. Keep the two-window
    # calculation and check how much a noise-only window can affect alignment.
    ip_only=None
    if info["mjd"]>56950:
        ip_only=panel(*([y[0][:0],y[1] if mask is None else y[1][mask]] for y in (x,t,r)))
    return dict(index=index,split=split,delay=delay,mjd=info["mjd"],backend=info["BACKEND"],
                pairs=pairs,converged=selection,main=main,noise=noise,full=full,masked=corrected,ip_only=ip_only)


def summarize(rows,mask):
    cells=[(row["masked"] if mask and row["masked"] else row["full"]) for row in rows]
    n=sum(sum(cell["n"]) for cell in cells)
    def summary(name):
        q=[c["models"][name] for c in cells]
        return dict(per_bin=sum(a["loss"] for a in q)/n,edge=sum(a["edge"] for a in q),
                    fit_failures=sum(not a["success"] for a in q))
    def compare(first,second):
        delta=[c["models"][first]["loss"]-c["models"][second]["loss"] for c in cells]
        return dict(per_bin=sum(delta)/n,better=sum(d<0 for d in delta),per_date=delta)
    key="fixed/alternate/common"
    return dict(n=n,dates=len(cells),models={name:summary(name) for name in cells[0]["models"]},
                against={name:compare(key,name) for name in ("constant","reversed","fixed/reference/common",
                          "drift/alternate/common","published/common","degree_2/common")},
                extra_phase=compare("fixed/alternate/split",key))


def reduce(packets):
    todo={(i,s,d) for i in range(47) for s in SPLITS for d in DELAYS}
    parts={}
    for p,f in packets:
        a=f["readout.json"]
        key=p["epoch"],p["split"],p["delay"]
        if key not in todo or key!=(a["index"],a["split"],a["delay"]):raise ValueError("unexpected test")
        todo.remove(key)
        parts[key]=a
    if todo:raise ValueError("missing observation")
    result={}
    for s in SPLITS:
        for d in DELAYS:
            rows=[parts[i,s,d] for i in range(47)]
            if sum(a["masked"] is not None for a in rows)!=8:raise ValueError("pole count")
            late=[r for r in rows if r["ip_only"]]
            if len(late)!=18:raise ValueError("late count")
            a=dict(full=summarize(rows,False),masked=summarize(rows,True),
                   late=summarize(late,True),late_ip=summarize([dict(r,full=r["ip_only"]) for r in late],False),
                   unconverged=[r["index"] for r in rows if not all(r["converged"].values())])
            for b in ("PUPPI","BON","ASP"):
                a[b]=summarize([row for row in rows if row["backend"]==b],True)
            result[f"{s}/{d}"]=a
    return dict(results=result,dates=poles.inputs()[0].tolist())


if __name__=="__main__":
    if sys.argv[1]=="reduce":
        from rip_queue.parallel_reductions import parents
        packets,hashes=parents("j1906-readout")
        evidence("readings",dict(reduce(packets),inputs=hashes))
    else:
        from . import test_readout
        suite=unittest.defaultTestLoader.loadTestsFromModule(test_readout)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():raise ValueError("readout controls")
        evidence("readout",run(int(sys.argv[1]),sys.argv[2],sys.argv[3]))
    verdict("diagnostic")
