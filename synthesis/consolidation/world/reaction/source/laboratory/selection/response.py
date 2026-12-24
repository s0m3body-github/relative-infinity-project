"""Observed phases under earlier Stanford pulse envelopes and fixed resonance biases."""
import csv
from itertools import product
import json
from math import hypot, log
from pathlib import Path
import sys
import unittest
import numpy as np

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from rip_queue.parallel_reductions import parents
from foundations.five_dimensional_model.clock_and_fall.ring import records
from . import pulse as q
from .bounds import HERE, SOURCES as ORIGINAL, TAU, phase


SOURCES = ORIGINAL|{k:sha(HERE/k) for k in ("response.py","pulse.py","test_pulse.py","pulse.md","bounds_results.json")}|{
    k:sha(phase.HERE/"timing"/k) for k in
    ("bragg_paths.py","bragg_exchange.py","phase_oscillator.py","return_phases.py","population.csv")}
HEIGHTS = sorted({r.height for r in phase.readings()})+[.04]
PATHS = [(i,c) for i in range(6) for c in records.NAMES[:3]]+[(6,"wide")]
CHECKS = ("tests","exchange","memory")
GRID = dict(part=[*CHECKS,*(f"beam_{r}_{m}_{d}" for r,m,d in product(q.RES,q.DESIGNS,q.BIASES)),
                  *(f"path_{r}_{t}_{i}_{c}" for r,t,(i,c) in product(q.RES,TAU,PATHS))])


def run(part):
    if part in CHECKS:
        names = {"tests":[__package__+".test_pulse"],
                 "exchange":["simulator.test_bragg_exchange"],
                 "memory":["simulator.test_phase_memory","simulator.test_neighborhood_measurements.ThreeCloudTests"]}[part]
        r = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(names))
        return dict(ok=r.wasSuccessful(),tests=r.testsRun)
    if part.startswith("beam_"):
        _,res,m,d = part.split("_")
        return q.optics(m,int(d),res)
    _,res,t,i,c = part.split("_")
    return dict(raw=q.path(HEIGHTS[int(i)],c,int(t)/1000,q.velocities(res),q.RES[res][1]).tolist())


def population():
    with (phase.HERE/"timing"/"population.csv").open() as f:
        rows = [{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
    assert [r["upper_probability"] for r in rows]==list(q.POP)
    M = np.array([[1.,-1.,0.],[0.,-1.,1.]])
    covariance = M@np.diag([r["statistical_se_rad"]**2 for r in rows])@M.T
    obs = M@[r["observed_rad"] for r in rows]
    def compare(values):
        pred = M@values
        delta = pred-obs
        return dict(phases=list(values),prediction=pred.tolist(),residual=delta.tolist(),
                    chi2=float(delta@np.linalg.solve(covariance,delta)))
    return compare,dict(inputs=rows,observed=obs.tolist(),covariance=covariance.tolist(),
                     maximum=-2*log(.05),reference=compare([r["standard_rad"] for r in rows]))


def reading(arr,profiles,bias,second):
    def w(name):
        def cloud(d,i):
            x,y = profiles[d]["weights"][str(name)]
            return np.array(x[i])+1j*np.array(y[i])
        return np.array([cloud(bias,0),cloud(second,1)])
    wide,narrow = w(52),w(4)
    phases = []
    for i in range(6):
        x = q.read(arr[i,"wide"],wide,1.)
        y,z = (q.read(arr[i,c],narrow,13.) for c in ("upper","lower"))
        phases.extend((x,y,z,x-(y+z)/2))
    changes = [q.read(arr[6,"wide"],w(p),1.)[0] if str(p) in profiles[bias]["weights"] else None
               for p in q.POP]
    return np.array(phases),changes


def verified_grid():
    # Reuse the successful paths and beams from 2ecff90. The only changed
    # optical case is the biased train with no velocity-selective braking.
    archive = SOURCES|{
        "response.py":"9b7b640bbbf1beb1ada33582764597e8792d09fc395a984a3a63ecfb77e414df",
        "pulse.py":"8be8d0f16f83764a7a020a172ecf0a974b0b0609f884fb6f0cf17c5c4b6306ec",
        "test_pulse.py":"38b8098e06c360e6484abda044d1ae484ff52bda766ad66f611b006956b1461d"}
    def revised(p):
        x = p["part"]
        return x=="tests" or ("_train_" in x and not x.endswith("_0"))
    packets,ids = parents("world-pulse-selection-run",revision_group=revised)
    rows,prior = {},[]
    for params,files in packets:
        key = params["part"]
        r = files["reading.json"]
        if r["sources"]==archive and not revised(params):
            prior.append(key)
        elif r["sources"]!=SOURCES:
            raise ValueError(f"Unverified inputs for {key}")
        if key in rows or params!=r["parameters"]:
            raise ValueError(f"Unexpected parameter set for {key}")
        rows[key] = r["row"]
    if set(rows)!=set(GRID["part"]):
        raise ValueError("Incomplete velocity and pulse grid.")
    return rows,ids,dict(archive=archive,prior=sorted(prior))


def score():
    rows,ids,reused = verified_grid()
    checks = {k:rows[k] for k in CHECKS}
    flags = [k for k,r in checks.items() if not r["ok"]]
    arch = json.loads((HERE.parent/"phase_results.json").read_bytes())["standard"]
    old = arch["nominal"]
    runs = [r._asdict()|phase.reductions([r])[0] for r in phase.readings()]
    assert [(r["height"],r["channel"]) for r in old]==list(product(HEIGHTS[:-1],records.NAMES))
    pop,controls = population()
    def col(k):
        return np.asarray([a[k] for a in old])
    def pulls(y,pos):
        return (y-col("observed"))/np.hypot(col("se"),pos)
    ref = pulls(col("reference"),col("reference_position_se"))
    protect = abs(ref)<=2
    assert int(protect.sum())==22
    def detail(a):
        y = a[:,0]
        p = records.POSITION_SE*np.hypot(a[:,1],a[:,2])
        fixed = pulls(y,col("local_position_se"))
        own = pulls(y,p)
        def lost(z):
            return [j for j,val in enumerate(z) if abs(val)>2]
        return dict(predictions=y.tolist(),residuals=(y-col("observed")).tolist(),
                    position_se=p.tolist(),fixed=fixed.tolist(),own=own.tolist(),
                    fixed_misses=lost(fixed),own_misses=lost(own),
                    reference_misses=[j for j in lost(fixed) if protect[j]],
                    protected_max=float(abs(fixed[protect]).max()))
    out,beams,per_run = {},{},{}
    max_shift = max_grad = max_pop = max_gain = max_base = 0.
    for design in q.DESIGNS:
        profiles = {r:{d:rows[f"beam_{r}_{design}_{d}"] for d in q.BIASES} for r in q.RES}
        for d in q.BIASES:
            initial,final = (profiles[r][d] for r in ("lo","hi"))
            beams[f"{design}/{d}"] = {k:v for k,v in final.items() if k!="weights"}
            max_gain = max(max_gain,max(abs(initial["gain"][k]-final["gain"][k]) for k in ("4","52")))
        for t in TAU:
            arrays = {r:{(i,c):np.array(rows[f"path_{r}_{t}_{i}_{c}"]["raw"]) for i,c in PATHS} for r in q.RES}
            for (i,c),a in arrays["hi"].items():
                if i==6:
                    continue
                j = 4*i+records.NAMES.index(c)
                base = (1 if c=="wide" else 13)*(a[0,0,a.shape[2]//2]-a[0,1,a.shape[2]//2])
                max_base = max(max_base,abs(float(base)-old[j]["local"]))
            for d in q.BIASES:
                for e in ((d,-d) if d else (d,)):
                    key = f"{design}/{t}/{d}/{e}"
                    (a,u),(b,v) = (reading(arrays[r],profiles[r],d,e) for r in ("lo","hi"))
                    delta = np.max(abs(a-b),axis=0)
                    max_shift = max(max_shift,float(delta[0]))
                    max_grad = max(max_grad,records.POSITION_SE*float(hypot(*delta[1:])))
                    if [x is None for x in u]!=[x is None for x in v]:
                        flags.append(key+"-population")
                    max_pop = max([max_pop]+[abs(x-y) for x,y in zip(u,v) if x is not None and y is not None])
                    s = detail(b)
                    s.update(population=pop(v) if None not in v else dict(phases=v,unreachable=True),
                             phase_refinement=float(delta[0]))
                    if d==0 and (s["fixed_misses"]!=[17,19,21] or s["population"]["chi2"]>controls["maximum"]):
                        flags.append(key)
                    out[key] = s
                    if t==380 and d==0:
                        per_run[key] = []
                        for r in runs:
                            j = 4*HEIGHTS.index(r["height"])
                            per_run[key].append(dict(height=r["height"],run=r["number"],
                                residuals=[float(b[j+l,0]-r[c]) for l,c in enumerate(records.NAMES)],
                                reference_residuals=[old[j+l]["reference"]-r[c] for l,c in enumerate(records.NAMES)]))
    if max_shift>2.e-5 or max_grad>2.e-5 or max_base>1.e-8 or max_pop>2.e-5 or max_gain>5.e-4:
        flags.append("resolution")
    centered = {k:r for k,r in out.items() if k.endswith("/0/0")}
    def stats(items):
        return dict(count=len(items),all_reference=[k for k,r in items.items() if not r["reference_misses"]],
                    all24=[k for k,r in items.items() if not r["fixed_misses"]],
                    own_all_reference=[k for k,r in items.items() if not any(protect[i] for i in r["own_misses"])],
                    upper895=[min(r["fixed"][21] for r in items.values()),max(r["fixed"][21] for r in items.values())],
                    upper431=[min(r["fixed"][17] for r in items.values()),max(r["fixed"][17] for r in items.values())],
                    infeasible=[k for k,r in items.items() if r["population"].get("unreachable")],
                    maximum_contrast=max(abs(x) for r in items.values() for x in r["population"].get("prediction",[])),
                    maximum_chi2=max(r["population"].get("chi2",0) for r in items.values()))
    return dict(inputs=ids,sources=SOURCES,reused=reused,grid=GRID,resolutions=q.RES,flags=flags,checks=checks,
                numerical=dict(phase=max_shift,placement=max_grad,population=max_pop,central=max_base,gain=max_gain),
                centered=stats(centered),total=stats(out),reference=ref.tolist(),observations=old,
                population=controls,beams=beams,runs=runs,per_run=per_run,results=out)


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        z = run(part)
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=z))
        verdict("diagnostic" if z.get("ok",True) else "gap")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
