"""An independent horizontal shot and the scale of a source-correlated readout error."""
from itertools import product
from pathlib import Path
import json
import sys
import unittest

import numpy as np
from scipy.optimize import least_squares
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import distance as d

HERE = Path(__file__).parent
FILES = ("fringe.md","fig54.txt","test_horizontal.py","horizontal.py","distance_results.json")
SOURCES = d.SOURCES|{k:sha(HERE/k) for k in FILES}
ARCHIVE = json.loads((HERE/"distance_results.json").read_text())
ROWS = ARCHIVE["standard"]["nominal"]
PRIOR = ARCHIVE["results"]["corrected"]
X = np.arange(1,71)-35.5
SCALE = (1,13,13)
MODELS = ("full","fixed","shared","additive","plain","ideal")
CROPS = ("all","left","right","both")
MASKS = (*CROPS,"centre",*(f"drop{i}" for i in range(14)))
GRID = dict(part=["tests","intervals","curve",*MASKS,*(f"scan_{i}_{j}_{swap}_{m}"
                  for i,j,swap,m in product((4,5),range(3),range(2),CROPS))])


def panels():
    rows = (HERE/"fig54.txt").read_text().splitlines()
    assert len(rows)==174
    result = []
    for group,n in ((rows[:87],7),(rows[87:],8)):
        pts = np.array([ln.split()[1:] for ln in group[:70]],float)
        assert np.all(abs(pts[:,1]-pts[:,3])<.003)
        curve = np.array(group[70][6:].replace(" L "," ").split(),float).reshape(-1,2)
        ticks = np.array([ln.split()[1:] for ln in group[71:]],float)
        x0,y0 = ticks[0]
        step = (ticks[n-1,0]-x0)/(10*(n-1))
        marks = ticks[n+1:-1,1]
        height = (marks[-1]-marks[0])/(.2*(len(marks)-1))
        x = (pts[:,0]-x0)/step
        assert np.all(np.diff(curve[:,0])>0)
        grey = np.interp(pts[:,0],curve[:,0],curve[:,1])
        result.append(dict(y=(pts[:,1]-y0)/height,curve=(grey-y0)/height,
                           deviation=float(max(abs(x-X-35.5)))))
    return result


def mask(name):
    x = np.arange(70)
    if name.startswith("drop"):
        return x//5!=int(name[4:])
    return {"all":x>=0,"left":x>=10,"right":x<60,
            "both":abs(X)<25,"centre":abs(X)<20}[name]


def wrap(a):
    return np.angle(np.exp(1j*a))


def envelope(q,x):
    return np.exp(-q[4]*((x-q[5])/35)**2)


def asymmetry(q,x,sign,angle,model="full"):
    c,k,_,bias,_,_ = q
    v = c*envelope(q,x)*np.cos(sign*k*x+angle)
    if model in ("plain","additive"):
        return bias+v
    return (bias+v)/(1+bias*v)


def fit(y,model,select):
    valid = np.ones((2,6),bool)
    if model=="fixed":
        valid[:,5] = False
    if model=="shared":
        valid[1,1] = False
    if model in ("ideal","plain"):
        valid[:,4:] = False
    if model=="ideal":
        valid[:,3] = False
    def params(v):
        q = np.zeros((2,6))
        q[valid] = v
        if model=="shared":
            q[1,1] = q[0,1]
        return q
    def residual(v):
        return np.array([asymmetry(q,X,1,q[2],model) for q in params(v)])-y
    lo = np.tile([.05,.075,-np.pi,-.35,0.,-15.],(2,1))
    hi = np.tile([.99,.22,np.pi,.35,4.,15.],(2,1))
    solutions = []
    for k in (.12,.16):
        start = np.tile([.6,k,0.,.04,.25,0.],(2,1))
        res = least_squares(lambda v:residual(v)[:,select].ravel(),start[valid],
                            bounds=(lo[valid],hi[valid]),max_nfev=700,ftol=1.e-12,gtol=1.e-12)
        if res.success:
            solutions.append(res)
    p = min(solutions,key=lambda sol:sol.cost)
    q = params(p.x)
    err = residual(p.x)
    def rms(e):
        return np.sqrt(np.mean(e**2,axis=1)).tolist()
    report = dict(q=q.tolist(),phase=float(wrap(q[0,2]-q[1,2])),
                  rms=rms(err[:,select]),edge=int(np.count_nonzero(p.active_mask)))
    if np.all(select):
        report["residual"] = err.tolist()
    else:
        report["held"] = rms(err[:,~select])
    return report


def clouds(i,j):
    p = d.p
    result = np.zeros(2)
    for w,s,m,sep in p.time_samples(d.H[i],96):
        z = m+(0,1,-1)[j]*s
        half = s/SCALE[j]
        for k,r in enumerate((z,z-sep)):
            result[k] += w*(p.sector_kernel(r+half)-p.sector_kernel(r-half))
    return result*(-p.RECOIL_MASS*p.G*p.MASS/p.HBAR)


def intersect(a,lo,hi,pick):
    valid = pick[a[pick]!=0]
    zero = pick[a[pick]==0]
    if np.any((lo[zero]>0)|(hi[zero]<0)):
        return dict(ok=False,fixed=zero[(lo[zero]>0)|(hi[zero]<0)].tolist())
    l,h = np.sort(np.array([lo[valid]/a[valid],hi[valid]/a[valid]]),axis=0)
    return dict(ok=bool(max(l)<=min(h)),bounds=[int(valid[l.argmax()]),int(valid[h.argmin()])],
                range=[float(max(l)),float(min(h))])


def intervals():
    local,obs,se,geo = np.array([[r[k] for k in ("local","observed","se","local_position_se")]
                                 for r in ROWS]).T
    groups = {"target":np.array([21]),"priority":np.array(PRIOR["required"]),
              "other":np.array([i for i in PRIOR["required"] if i!=21]),"all":np.arange(24)}
    modes = dict(raw=[1,13,13,-12],recoil=[1,1,1,0],narrow=[0,13,13,-13],
                 upper=[0,13,0,-6.5],gain=local)
    out = {}
    for name,e in (("propagated",np.hypot(se,geo)),("nominal",se)):
        lo,hi = obs-local-2*e,obs-local+2*e
        out[name] = {mode:{group:intersect(np.resize(coef,24),lo,hi,pick)
                           for group,pick in groups.items()} for mode,coef in modes.items()}
    out["delta"] = float((obs[21]-local[21])/13)
    return out


def read(q,sign,pick,model,values):
    x,y = X[pick],values[:,pick]
    if model=="matched":
        y = (y-q[3])/(1-q[3]*y)
        env = envelope(q,x)
    else:
        env = np.ones_like(x)
    design = np.array([np.ones_like(x),env*np.cos(q[1]*x),-sign*env*np.sin(q[1]*x)])
    params = y@np.linalg.pinv(design)
    return np.arctan2(params[:,2],params[:,1])


def scan(q,residual,ds,pick,model,n):
    t = np.arange(n)*(2*np.pi/n)
    errors = np.empty((2,2,n))
    jumps = []
    wind = []
    for i,step in enumerate(ds):
        for j,sign in enumerate((-1,1)):
            def error(angle):
                a = asymmetry(q[i],X,sign,angle[:,None])+residual[i]
                measured = read(q[i],sign,pick,model,a)
                inc = wrap(np.roll(measured,-1)-measured)
                jumps.append(float(max(abs(inc))))
                wind.append(int(round(sum(inc)/(2*np.pi))))
                return wrap(measured-angle)
            errors[i,j] = wrap(error(t+step)-error(t))
    paired = errors[0]-errors[1]
    even = paired.mean(axis=0)
    widths = np.ptp(errors.mean(axis=1),axis=1)
    return dict(winding=sorted(set(wind)),jump=max(jumps),uniform=float(even.mean()),
                circular=float(np.angle(np.mean(np.exp(1j*paired)))),
                range=[float(min(even)),float(max(even))],
                arbitrary_lag=float(widths.sum()),single=float(np.max(abs(paired))),
                first_harmonic=float(abs(np.mean(even*np.exp(1j*t)))))


def run(k):
    if k=="tests":
        q = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromName(
                                         __package__+".test_horizontal"))
        return dict(tests=q.testsRun,ok=q.wasSuccessful())
    if k=="intervals":
        return intervals()
    panels0 = panels()
    y = np.array([p["curve" if k=="curve" else "y"] for p in panels0])
    if not k.startswith("scan"):
        result = {m:fit(y,m,mask(k if k!="curve" else "all")) for m in MODELS}
        if k in ("curve","all"):
            result.update(values=y.tolist(),errors=[p["deviation"] for p in panels0])
        return result
    _,a,b,swap,name = k.split("_")
    i,j = int(a),int(b)
    ds = clouds(i,j)
    p = fit(y,"full",mask("all"))
    q,r = np.array(p["q"]),-np.array(p["residual"])
    if swap=="1":
        q,r = q[::-1],r[::-1]
    out = {}
    for model,noise in product(("matched","simple"),(0,1)):
        z = scan(q,noise*r,ds,mask(name),model,4096)
        low = scan(q,noise*r,ds,mask(name),model,1024)
        z["refine"] = max(abs(low[field]-z[field]) for field in
                          ("uniform","circular","arbitrary_lag","single","first_harmonic"))
        out[model+str(noise)] = z
    return dict(row=4*i+j,delta=ds.tolist(),scans=out,
                replay=float((ds[0]-ds[1])*SCALE[j]-ROWS[4*i+j]["local"]))


def compare():
    data,digests = collect("world-horizontal-run",GRID,lambda q:q["sources"]==SOURCES)
    items = {k:v["row"] for (k,),v in data.items()}
    tests = items["tests"]
    flags = [] if tests["ok"] else ["tests"]
    full = items["all"]["full"]
    shift = items["intervals"]
    required = -shift["propagated"]["raw"]["target"]["range"][1]
    displacement = []
    for q in full["q"]:
        displacement.append({str(eta):[float(x/(q[1]*eta)) for x in (-required,shift["delta"])]
                             for eta in (1.,.05,.01)})
    robust = {}
    for m in MODELS:
        def extent(keys):
            a = [items[k][m]["phase"] for k in keys]
            return [min(a),max(a)]
        robust[m] = dict(data=items["all"][m]["phase"],curve=items["curve"][m]["phase"],
                         crop=extent(MASKS[:5]),blocks=extent(MASKS[5:]))
    scans = {k:v for k,v in items.items() if k.startswith("scan")}
    if any(abs(q["replay"])>1.e-7 for q in scans.values()):
        flags.append("clouds")
    stats = {}
    for method in next(iter(scans.values()))["scans"]:
        def bounds(selections):
            vals = [p["scans"][method] for p in selections]
            return {field:max(abs(q[field]) for q in vals) for field in
                    ("jump","uniform","circular","single","first_harmonic","arbitrary_lag","refine")}|{
                    "range":[min(q["range"][0] for q in vals),max(q["range"][1] for q in vals)]}
        for k,p in scans.items():
            q = p["scans"][method]
            if q["winding"]!=[1] or q["jump"]>.05 or abs(q["uniform"])>1.e-9 or q["refine"]>5.e-6:
                flags.append(k+"/"+method)
        target = {k:q for k,q in scans.items() if q["row"]==21}
        stats[method] = dict(all=bounds(scans.values()),upper=bounds(target.values()),
                             uncut=bounds(q for k,q in target.items() if k.endswith("_all")))
        for case in ("upper","uncut"):
            t = stats[method][case]
            if t["arbitrary_lag"]>1.e-12:
                t["tv_needed"] = required/t["arbitrary_lag"]
    return dict(inputs=digests,sources=SOURCES,flags=flags,tests=tests,intervals=shift,required=required,
                pixels=displacement,phases=robust,stats=stats,scans=scans,
                shots={k:items[k] for k in ("curve",*MASKS)})


if __name__=="__main__":
    if len(sys.argv)>1:
        k = sys.argv[1]
        z = run(k)
        evidence("reading",dict(parameters=dict(part=k),sources=SOURCES,row=z))
        verdict("gap" if not z.get("ok",True) else "diagnostic")
    else:
        z = compare()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
