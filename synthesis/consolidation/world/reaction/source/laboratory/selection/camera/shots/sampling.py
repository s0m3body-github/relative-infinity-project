"""Sample two camera populations with a shared random phase at the published delays."""
from itertools import product
import json
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import bounds as b
from . import trials as t

FILES = ("test_sampling.py","sampling.py","sampling.md","range_results.json")
SOURCES = b.SOURCES|{name:sha(t.HERE/name) for name in FILES}
PRIOR = json.loads((t.HERE/"range_results.json").read_bytes())
assert PRIOR["sources"]==b.SOURCES and not PRIOR["flags"]
INFO = b.SHOTS["summary"]
OBS = b.SHOTS["published"]
OPTIONS = {"maximum":("maximum/2","original"),"short":("short/8","original"),
           "level":("maximum/2","conditional"),"shortlevel":("short/8","conditional")}
MODELS = (*OPTIONS,"reference","fast","slow")
CENTRES = ("0","-3.5")
BATCHES,SCANS,FITS,M = 4,4096,128,20
CASES = tuple(product(("30","60","90"),MODELS,CENTRES))
GRID = dict(part=["tests",*["_".join((*k,str(j))) for k in CASES for j in range(BATCHES)]])


def observations(n):
    rows = b.SHOTS["scans"][n]
    x = np.array([a["delay"] for a in rows])
    y = {"box":np.array([a["box"] for a in rows])}
    grey,red = t.DELAYS[int(n)]
    if n=="30":
        y["trace"] = np.where(x==red,INFO[n]["red"]["scatter"],y["box"])
    if n=="90":
        y["centroid"] = np.array([a["scatter"] for a in rows])
    return x,y,(x!=grey)&(x!=red)


def pick(n,model,centre):
    key,kind = OPTIONS[model]
    return PRIOR["results"][n+"/"+key][centre+"/"+kind]


def response(n,model,centre):
    if model in OPTIONS:
        return np.array(pick(n,model,centre)["response"])
    q = OBS[n]["time"]
    tau = {"reference":q["reference"],"fast":q["imaging_us"][0],"slow":q["imaging_us"][2]}[model]
    x,_,_ = observations(n)
    out = np.zeros((len(x),5))
    out[:,0] = .5
    out[:,1] = .5*OBS[n]["contrast"]["value"]*np.exp(-.5*((x-float(centre))/tau)**2)
    return out


def signal(params,theta):
    d,zr,zi,gr,gi = params.T[:,:,None]
    u,v = np.cos(theta),np.sin(theta)
    return (d+zr*u-zi*v)/(1+gr*u-gi*v)


def moments(y,w):
    v = y.var(axis=-1)
    h = np.mean((y-y.mean(axis=-1,keepdims=True))**4,axis=-1)
    a = v+w**2
    return 8*a,64/M*(h+6*v*w**2+3*w**4-(M-3)/(M-1)*a**2)


def statistic(sims,means,variances,y,mask):
    q = (sims**2-means)**2/variances
    values = {}
    for kind,ys in y.items():
        pulls = (ys**2-means)/np.sqrt(variances)
        def row(p,z):
            actual = float(p@p)
            score = z.sum(axis=1)
            return dict(observed=actual,pulls=p.tolist(),mean=float(score.mean()),
                        ge=int(np.count_nonzero(score>=actual)))
        values[kind] = row(pulls,q)
        if kind=="box":
            values["excluded"] = row(pulls[mask],q[:,mask])
    return values


def run(k):
    if k=="tests":
        group = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_sampling")
        s = unittest.TextTestRunner().run(group)
        return dict(ok=s.wasSuccessful(),tests=s.testsRun)
    n,model,centre,batch = k.split("_")
    x,y,mask = observations(n)
    terms = response(n,model,centre)
    rng = np.random.default_rng([23711269,int(n),int(batch)])
    p = signal(terms,rng.uniform(0.,2*np.pi,(SCANS,len(x),M)))
    noise = rng.normal(size=p.shape)
    out = {}
    refine = 0.
    times = []
    failed = []
    for name,w in (("measured",INFO[n]["grey"]["sample"]),("typical",.030)):
        sims = np.sqrt(8)*(p+w*noise).std(axis=2,ddof=1)
        def evaluate(grid):
            return moments(signal(terms,np.arange(grid)*(2*np.pi/grid)),w)
        coarse,fine = evaluate(256),evaluate(512)
        refine = max(refine,float(np.max(abs(np.array(fine)/np.array(coarse)-1.))))
        out[name] = statistic(sims,*fine,y,mask)
        if name=="measured":
            for j,row in enumerate(sims[:FITS]):
                try:
                    value = t.curve(x,row,"printed",None)["time"]
                    if not np.isfinite(value):
                        raise ValueError("nonfinite width")
                    times.append(value)
                except (ValueError,np.linalg.LinAlgError) as e:
                    failed.append([j,str(e)])
    return dict(refine=refine,times=times,failed=failed,statistics=out)


def reduce_case(rows,target):
    times = np.concatenate([r["times"] for r in rows])
    measure = {}
    for name,base in rows[0]["statistics"].items():
        result = {}
        for key,first in base.items():
            items = [r["statistics"][name][key] for r in rows]
            assert all(np.isclose(i["observed"],first["observed"],rtol=1.e-12) for i in items)
            n = sum(i["ge"] for i in items)
            result[key] = first|dict(ge=n,rank=(1+n)/(1+SCANS*BATCHES),
                                    mean=sum(i["mean"] for i in items)/BATCHES,
                                    ge_batches=[i["ge"] for i in items])
        measure[name] = result
    failed = [r["failed"] for r in rows]
    assert len(times)+sum(map(len,failed))==FITS*BATCHES
    return dict(time=np.quantile(times,[.025,.5,.975]).tolist(),observed=target,
                below=int(np.count_nonzero(times<=target)),valid=len(times),failed=failed,
                boundary=int(np.count_nonzero((times<=.50001)|(times>=139.99999))),
                stats=measure,refine=max(r["refine"] for r in rows))


def compare():
    data,digests = collect("world-trial-sampling-run",GRID,lambda z:z["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    results = {}
    for n,model,centre in CASES:
        key = "_".join((n,model,centre))
        rows = [data[f"{key}_{i}",]["row"] for i in range(BATCHES)]
        q = reduce_case(rows,INFO[n]["curves"]["box"]["printed"]["time"])
        if any(q["failed"]) or q["boundary"] or q["refine"]>1.e-10:
            flags.append(key)
        for group in q["stats"].values():
            if any(abs(s["mean"]-len(s["pulls"]))>.25 for s in group.values()):
                flags.append(key+"/mean")
        results[key] = q
    return dict(inputs=digests,sources=SOURCES,tests=tests,flags=flags,scans=SCANS*BATCHES,
                fits=FITS*BATCHES,results=results)


if __name__=="__main__":
    if len(sys.argv)>1:
        k = sys.argv[1]
        z = run(k)
        evidence("reading",dict(parameters=dict(part=k),sources=SOURCES,row=z))
        verdict("diagnostic" if z.get("ok",True) else "gap")
    else:
        z = compare()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
