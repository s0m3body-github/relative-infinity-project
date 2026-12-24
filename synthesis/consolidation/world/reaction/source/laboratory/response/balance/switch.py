"""Cross-channel predictions with upper narrow withheld from each calibration."""
from itertools import product
from pathlib import Path
import json
import sys
import unittest

import numpy as np
from scipy.optimize import linprog
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
FILES = ("switch.md","switch.py","test_switch.py","../distance_results.json")
SOURCES = {k:sha(HERE/k) for k in FILES}
OLD = json.loads((HERE/"../distance_results.json").read_text())
RUNS = OLD["standard"]["runs"]
V = np.array([1.,13.,13.])
H = sorted({q["height"] for q in RUNS})
MODELS = ("corrected","reference","coast","fixed","incoming")
CASES = ("base","gain","bias","both")
GRID = dict(part=["tests","repeat",*(f"{m}_{k}" for m,k in product(MODELS,CASES))])


def inputs(model):
    names = ("wide","upper","lower")
    y = np.array([[q[k] for k in names] for q in RUNS])
    e = np.array([[q[k+"_error"] for k in names] for q in RUNS])
    i = np.array([H.index(q["height"]) for q in RUNS])
    if model=="reference":
        phase = np.array([r["reference"] for r in OLD["standard"]["nominal"]])
    else:
        phase = np.array(OLD["results"][model]["phase"])
    return phase.reshape(-1,4)[i,:3],y,e,i


def predict(p,y,e,case):
    # The upper row is evaluated only after computing both coefficients.
    take = [0,2]
    control = y[take]
    d = p[take]
    v = V[take]
    s = e[take]
    gain,bias = 1.,0.
    weights = np.zeros(2)
    if case=="both":
        gain,bias = np.linalg.solve(np.column_stack((d,v)),control)
        w = (p[1]-p[2])/(13*p[0]-p[2])
        weights = np.array([13*w,1-w])
    if case=="gain":
        a = d/s**2/np.sum((d/s)**2)
        gain = a@control
        weights = p[1]*a
    if case=="bias":
        a = v/s**2/np.sum((v/s)**2)
        bias = a@(control-d)
        weights = 13*a
    pred = gain*p[1]+13*bias
    res = pred-y[1]
    uncertainty = np.linalg.norm(s*weights)
    independent = np.hypot(e[1],uncertainty)
    half = 2*np.sum(s*abs(weights))
    return dict(gain=float(gain),bias=float(bias),forecast=float(pred),observed=float(y[1]),
                residual=float(res),direct=float(res/e[1]),coefficients=weights.tolist(),
                calibration_se=float(uncertainty),control_half=float(half),se=float(independent),
                pull=float(res/independent),gap=float(max(0.,abs(res)-half-2*e[1])),
                control_residual=(gain*d+bias*v-control).tolist())


def feasible(p,y,e,gain,bias):
    vectors,limits = [],[]
    base = np.zeros_like(y)
    for mode,slope,limit in ((gain,p,(0.,None)),(bias,np.tile(V,(len(p),1)),(None,None))):
        if mode=="none":
            if slope is p:
                base += p
            continue
        take = np.ones((1,len(p))) if mode=="fixed" else np.eye(len(p))
        for mask in take:
            vectors.append((slope*mask[:,None]).ravel())
            limits.append(limit)
    # Minimum max statistical residual with each fit. Positive scale cannot reverse a sign.
    z = np.column_stack(vectors)/e.ravel()[:,None]
    b = ((y-base)/e).ravel()
    ub = np.column_stack((np.vstack((z,-z)),-np.ones(2*len(b))))
    out = linprog(np.r_[np.zeros(len(vectors)),1.],A_ub=ub,b_ub=np.r_[b,-b],
                  bounds=limits+[(0.,None)],method="highs")
    assert out.success
    return dict(ok=bool(out.fun<=2+1.e-9),minimum=float(out.fun),parameters=out.x[:-1].tolist(),
                active=np.flatnonzero(abs(z@out.x[:-1]-b)>out.fun-1.e-7).tolist())


def latent(y,e,var_gain,var_bias):
    # c_i y_i - d_i V must enclose a single physical triple. Fix the affine
    # freedom by setting c_0=1 and d_0=0. Maximize the smallest positive c_i.
    n = len(y)
    a = np.eye(3+2*n+1)
    p,c,d,t = a[:3],a[3:3+n],a[3+n:-1],a[-1]
    z = [t-v for v in c]
    for i in range(n):
        for j in range(3):
            r = p[j]-y[i,j]*c[i]+V[j]*d[i]
            z.extend((r-2*e[i,j]*c[i],-r-2*e[i,j]*c[i]))
    bounds = [(None,None)]*3+[(1,1)]+[(0,None) if var_gain else (1,1)]*(n-1)
    bounds += [(0,0)]+[(None,None) if var_bias else (0,0)]*(n-1)+[(0,1)]
    out = linprog(-t,A_ub=z,b_ub=np.zeros(len(z)),bounds=bounds,method="highs")
    assert out.status in (0,2)
    if not out.success or out.x[-1]<1.e-9:
        return dict(ok=False)
    return dict(ok=True,physical=out.x[:3].tolist(),gains=(1/(c@out.x)).tolist(),
                biases=((d@out.x)/(c@out.x)).tolist())


def run(k):
    if k=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_switch")
        z = unittest.TextTestRunner().run(suite)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    if k=="repeat":
        _,y,e,ids = inputs("corrected")
        return {str(i):{q:latent(y[ids==i],e[ids==i],q in ("gain","both"),q in ("bias","both"))
                        for q in CASES} for i in (4,5)}
    model,case = k.split("_")
    p,y,e,ids = inputs(model)
    result = [predict(a,b,c,case) for a,b,c in zip(p,y,e)]
    pooled = []
    for i in range(len(H)):
        pick = np.flatnonzero(ids==i)
        w = e[pick,1]**-2
        w /= w.sum()
        v,r,s = np.array([[result[j][k] for j in pick] for k in ("forecast","residual","se")])
        pooled.append(dict(height=H[i],phase=float(w@v),residual=float(w@r),
                           se=float(np.linalg.norm(w*s)),pull=float(w@r/np.linalg.norm(w*s))))
    limits = {}
    if case=="both":
        groups = {"all":np.arange(9),"4":np.flatnonzero(ids==4),"5":np.flatnonzero(ids==5)}
        for name,pick in groups.items():
            limits[name] = {a+"/"+b:feasible(p[pick],y[pick],e[pick],a,b) for a,b in
                            product(("none","fixed","run"),repeat=2) if (a,b)!=("none","none")}
    return dict(rows=result,pooled=pooled,intervals=limits,
                negative=[i for i,z in enumerate(result) if z["gain"]<0],
                missed=[i for i,z in enumerate(result) if abs(z["pull"])>2],
                centre_missed=[i for i,z in enumerate(result) if abs(z["direct"])>2],
                gaps=[i for i,z in enumerate(result) if z["gap"]>0])


def compare():
    parents,ids = collect("world-switch-run",GRID,lambda q:q["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in parents.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    for model,field in (("corrected","local"),("reference","reference")):
        for i,z in enumerate(rows[model+"_base"]["pooled"]):
            q = OLD["standard"]["nominal"][4*i+1]
            if abs(z["phase"]-q[field])>1.e-8 or abs(z["se"]-q["se"])>1.e-10:
                flags.append(model+"/"+str(i))
    return dict(inputs=ids,sources=SOURCES,flags=flags,tests=tests,controls=rows.pop("repeat"),
                runs=RUNS,results=rows)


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
