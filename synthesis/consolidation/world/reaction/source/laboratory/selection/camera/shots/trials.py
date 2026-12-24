"""Reconstruct the two port fractions and fit the measured phase mixture."""
import json
from itertools import product
from math import log,pi,sqrt
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.optimize import least_squares,minimize_scalar
from scipy.special import logsumexp
from scipy.stats import chi2,t
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from .. import record

HERE = Path(__file__).parent
FILES = ("protocol.md","figure34.txt","figure35a.txt","trials.py","test_trials.py")
SOURCES = {k:sha(HERE/k) for k in FILES}|{k:sha(HERE.parent/k) for k in
            ("record.py","paths_results.json")}|{"figure35.json":sha(HERE.parent.parent/"figure35.json")}
PRIOR = json.loads((HERE.parent/"paths_results.json").read_bytes())["observations"]
DELAYS = {2:(2000,0),30:(100,-15),60:(100,0),90:(-50,1)}
TICKS = {2:(27.394425,107.607754),30:(127.596126,207.809455),
         60:(227.794006,308.007335),90:(327.995707,408.209036)}
Y0,Y1 = 25.270056,213.270044
TESTS = ("tests","timing","phase","clocks")
RES = {"lo":(256,100),"hi":(512,200)}
CAL = ("sample","population","low","high","narrow","typical","wide")
READOUT = ("fixed","offset","gain","lower","upper")
GRID = dict(part=[*TESTS,*(f"{n}_{a}_{b}_{r}" for n,a,b,r in product(DELAYS,CAL,READOUT,RES)
                           if b=="fixed" or a=="sample")])


def shots():
    lines = iter((HERE/"figure34.txt").read_text().splitlines())
    output = {}
    for n,delays in DELAYS.items():
        traces = []
        for j,dt in enumerate(delays):
            endpoints = []
            for _ in range(2):
                k,_,y,_,_,end = next(lines).split()
                assert k=="0.8331" and y==end
                endpoints.append(float(y))
            width,coords = next(lines).split(" ",1)
            assert width=="0.216"
            x,y = np.array([list(map(float,v.split())) for v in coords.split(" L ")]).T
            assert np.allclose([min(y),max(y)],endpoints,atol=.00001,rtol=0.)
            markers = []
            for _ in y:
                tag,c,u,v = next(lines).split()
                assert tag=="marker" and c==("58.428955","66.668701")[j]
                markers.append([float(u),float(v)])
            u,v = np.array(markers).T
            assert np.max(abs(u-1.383-109.10086-1.022274*x))<.012
            raw = (x-TICKS[n][0])*40/(TICKS[n][1]-TICKS[n][0])
            assert np.max(abs(raw-np.round(raw)))<.005
            labels = np.rint(raw).astype(int)
            assert np.all(np.diff(labels)==1)
            p = (y-Y0)/(Y1-Y0)
            q = ((341.40714-v)/1.022274-Y0)/(Y1-Y0)
            traces.append(dict(delay=dt,p=p.tolist(),alternate=q.tolist(),trial=labels.tolist(),
                       marker_error=float(max(abs(p-q))),x_error=float(max(abs(u-1.383-109.10086-1.022274*x)))))
        output[n] = traces
    assert not list(lines)
    return output


def scans():
    data = {n:[] for n in (30,60,90)}
    for line in (HERE/"figure35a.txt").read_text().splitlines():
        p = line.split(" Z")[0]
        if " C " in p:
            n = 60
            edge,y = map(float,p.split(" C ")[0].split())
            x = edge-1.5
            alt = y
        else:
            corners = np.array([list(map(float,xy.split())) for xy in p.split(" L ")])
            n = {4:30,3:90}[len(corners)]
            x,y = corners.mean(axis=0)
            alt = (corners[:,1].min()+corners[:,1].max())/2
        us = 200*(x-31.89269)/(204.241408-31.89269)-100
        def value(y):
            return float(.6*(y-224.294856)/(355.096772-224.294856))
        data[n].append(dict(delay=round(us),native_us=float(us),scatter=value(y),box=value(alt)))
    return data


def describe(p):
    p = np.array(p)
    size = len(p)
    d = size-1
    w = float(p.std(ddof=1))
    mean = float(p.mean())
    radius = float(t.ppf(.975,d)*w/sqrt(size))
    return dict(mean=mean,mean_interval=[mean-radius,mean+radius],
                mean_p=float(2*t.sf(abs(mean-.5)*sqrt(size)/w,d)),sample=w,population=float(p.std()),
                low=float(w*sqrt(d/chi2.ppf(.975,d))),high=float(w*sqrt(d/chi2.ppf(.025,d))),
                range=float(np.ptp(p)),minimum=float(p.min()),maximum=float(p.max()),
                scatter=w*sqrt(8),alternate=float(p.std())*sqrt(8))


def signal(cosine,contrast,method,d):
    y = contrast*cosine
    if method=="fixed":
        return .5+.5*y
    if method=="offset":
        return d+.5*y
    return d*(1+y)/(1+(2*d-1)*y)


def score(p,w,method,d,angular):
    cos = np.cos(pi*(np.arange(angular)+.5)/angular)
    norm = log(angular*w*sqrt(2*pi))
    def likelihood(c):
        delta = (p[:,None]-signal(cos,c,method,d))/w
        return float(np.sum(logsumexp(-.5*delta**2,axis=1)-norm))
    return likelihood


def fit(p,w,method,d,angular,cells):
    f = score(p,w,method,d,angular)
    grid = np.linspace(0.,1.,cells+1)
    values = np.array([f(z) for z in grid])
    maxima = [(values[0],0.),(values[-1],1.)]
    for i in np.flatnonzero((values[1:-1]>=values[2:])&(values[1:-1]>=values[:-2]))+1:
        r = minimize_scalar(lambda x:-f(x),bounds=(grid[i-1],grid[i+1]),method="bounded",
                            options=dict(xatol=1.e-10))
        maxima.append((-float(r.fun),float(r.x)))
    best,c = max(maxima)
    result = dict(contrast=c,log_likelihood=float(best),drop_zero=float(best-values[0]),
                  drop_full=float(best-values[-1]),w=w,centre=d,curvature_se=None,with_w_se=None)
    h = .00001
    if h<c<1-h:
        info = (2*best-f(c-h)-f(c+h))/h**2
        if info>0:
            def grad(u):
                g = score(p,u,method,d,angular)
                return (g(c+h)-g(c-h))/(2*h)
            dc = (grad(w+h)-grad(w-h))/(2*h*info)
            result.update(curvature_se=1/sqrt(info),with_w_se=sqrt(1/info+(dc*w)**2/(2*(len(p)-1))))
    return result


def curve(x,y,method,w):
    def residual(z):
        a,b,centre,width = z
        g = b*np.exp(-.5*((x-centre)/width)**2)
        return (a+g if method=="printed" else np.hypot(a,g))-y
    def loss(z):
        if w is not None:
            z = np.r_[sqrt(8)*w,z]
        return residual(z)
    i = int(w is not None)
    a = [.09,float(y.max()-.05),float(x[y.argmax()]),15.][i:]
    fit = least_squares(loss,a,bounds=([0.,0.,-50.,.5][i:],[.7,1.,50.,140.][i:]),
                        ftol=1.e-12,gtol=1.e-12,xtol=1.e-12)
    z = fit.x if w is None else np.r_[sqrt(8)*w,fit.x]
    cov = np.linalg.pinv(fit.jac.T@fit.jac)*float(fit.fun@fit.fun)/(len(y)-len(fit.x))
    return dict(floor=float(z[0]),amplitude=float(z[1]),centre=float(z[2]),time=float(z[3]),
                local_se=sqrt(float(cov[-1,-1])),rms=float(np.mean(fit.fun**2)**.5),residuals=fit.fun.tolist())


def run(k):
    if k=="tests":
        s = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_trials")
        x = unittest.TextTestRunner().run(s)
        return dict(ok=x.wasSuccessful(),tests=x.testsRun)
    if k in TESTS:
        return record.run(k)
    n,a,b,r = k.split("_")
    grey,red = shots()[int(n)]
    stats = describe(grey["p"])
    w = (stats|dict(narrow=.020,typical=.030,wide=.040))[a]
    d = dict(fixed=.5,lower=stats["mean_interval"][0],upper=stats["mean_interval"][1]).get(b,stats["mean"])
    y = np.array(red["p"])
    ans = fit(y,w,b,d,*RES[r])
    ans["published_difference"] = ans["contrast"]-PRIOR[n]["contrast"]["value"]
    return ans


def compare():
    data,digests = collect("world-trials-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = {k:rows.pop(k) for k in TESTS}
    flags = [k for k,q in tests.items() if not q["ok"]]
    result = {}
    changes = {}
    for label,q in rows.items():
        if label.endswith("_hi"):
            key = label[:-3]
            change = abs(q["contrast"]-rows[key+"_lo"]["contrast"])
            changes[key] = change
            if change>.0001:
                flags.append(key)
            result[key] = q
    inputs = shots()
    curves = scans()
    stats = {}
    for n,(g,r) in inputs.items():
        a,b = describe(g["p"]),describe(r["p"])
        entry = dict(grey=a,red=b,estimate=result[f"{n}_sample_fixed"],
                     moment=sqrt(max(0.,8*(b["sample"]**2-a["sample"]**2))))
        if n in curves:
            x = np.array([z["delay"] for z in curves[n]])
            matched = {}
            fits = {}
            for name in ("scatter","box"):
                y = np.array([z[name] for z in curves[n]])
                matched[name] = {k:dict(scan=float(y[x==p["delay"]][0]),
                        deviation=float(s["scatter"]-y[x==p["delay"]][0]),
                        alt_deviation=float(s["alternate"]-y[x==p["delay"]][0]))
                    for k,p,s in (("red",r,b),("grey",g,a))}
                fits[name] = dict(printed=curve(x,y,"printed",None),
                                  variance=curve(x,y,"variance",None),
                                  fixed=curve(x,y,"variance",a["sample"]))
            entry.update(matched=matched,curves=fits)
        stats[n] = entry
    return dict(inputs=digests,sources=SOURCES,tests=tests,flags=flags,shots=inputs,scans=curves,
                published=PRIOR,results=result,summary=stats,refinement=changes)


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
