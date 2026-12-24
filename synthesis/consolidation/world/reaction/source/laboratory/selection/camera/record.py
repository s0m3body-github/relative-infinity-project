"""Compare conserved trajectories with the five paired camera measurements."""
from itertools import product
import json
from math import exp, sqrt
from pathlib import Path
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import paths as p

HERE = Path(__file__).parent
FILES = ("record.py","paths.py","test_paths.py","paths.md","profiles_results.json","verified.json")
SOURCES = {k:sha(HERE/k) for k in FILES}|{k:sha(HERE.parent/k) for k in
            ("count_results.json","pulse.py","figure35.json")}
REPEATS = range(4)
TESTS = ("tests","timing","clocks","phase")
BASE = [(n,d,w) for n,d,w in product(p.ORDERS,p.DT,p.WIDTHS) if n!=2 or d==1000]
GRID = dict(part=[*TESTS,*(f"{n}_{d}_{w}_{r}_{i}" for (n,d,w),r,i in product(BASE,p.RES,REPEATS))])


def run(k):
    if k in TESTS:
        mods = {"tests":[__package__+".test_paths",__package__+".test_envelope",__package__+".test_profiles"],
                "timing":["simulator.test_bragg_exchange","simulator.test_stanford_timing"],
                "clocks":["simulator.test_log_exchange_parity","simulator.test_clock_and_fall"],
                "phase":["simulator.test_phase_memory","simulator.test_neighborhood_measurements.ThreeCloudTests"]}[k]
        x = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromNames(mods))
        return dict(ok=x.wasSuccessful(),tests=x.testsRun)
    n,d,w,r,i = k.split("_")
    return p.trial(int(n),int(d),float(w),r,int(i))


def mean(x):
    return float(np.mean(x))


def se(x):
    return float(np.std(x,ddof=1)/sqrt(len(x)))


def parts(trials,j,L):
    rows = [t["bins"][j] for t in trials]
    keep = exp(-(trials[0]["n"]-1)/L)
    good = np.array(rows[0]["main"])*keep
    direct = np.tile(good,(len(rows),1))
    failed = np.array([a["missed"] for a in rows])*keep
    photons = np.array([a["light"][str(L)] for a in rows])
    return dict(good=direct,failed=failed,photons=photons,signal=rows[0]["amp"]*keep,
                time=rows[0]["time"],shear=rows[0]["shear"])


def ports(packets,mode):
    x = packets["good"]
    if mode!="silent":
        x = x+packets["failed"]
    if mode=="both":
        x = x+packets["photons"]
    return x


def compare(x,target):
    y = target["value"]
    return float((x-y)/(target["high"]-y if x>y else y-target["low"]))


def evaluate(a,b,mode,target):
    output = ports(a,mode)
    total = output.sum(axis=1)
    ref = ports(b,mode).sum(axis=1)
    counts = total/ref
    vis = a["signal"]/total
    c = mean(total)/mean(ref)
    v = a["signal"]/mean(total)
    return dict(count=c,contrast=v,count_se=se(counts),contrast_se=se(vis),
                count_pull=compare(c,target["count"]),contrast_pull=compare(v,target["contrast"]),
                clock=a["time"],clock_pull=compare(a["time"],target["time"]) if "time" in target else None,
                missed=mean(a["failed"].sum(axis=1))/mean(ref) if mode!="silent" else 0.,
                scattered=mean(a["photons"].sum(axis=1))/mean(ref) if mode=="both" else 0.,
                main=mean(a["good"].sum(axis=1))/mean(ref),amplitude=a["signal"]/mean(ref),
                port_totals=np.mean(output,axis=0).tolist(),
                phase_at_zero=float(np.angle(complex(v))),single_port_at_minus_46_5_us=a["shear"])


def score():
    data,ids = collect("world-camera-paths-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = {k:rows.pop(k) for k in TESTS}
    flags = [k for k,q in tests.items() if not q["ok"]]
    pts = json.loads((HERE.parent/"count_results.json").read_bytes())["observations"]
    summary,examples,central = {},{},{}
    check = {}
    groups = {}
    for (n,d,w),r in product(BASE,p.RES):
        trials = [rows[f"{n}_{d}_{w}_{r}_{i}"] for i in REPEATS]
        groups[n,d,w,r] = trials
        key = f"{n}/{d}/{w}/{r}"
        rate = mean([a["observed_rate"] for a in trials])
        exact = trials[0]["success"]
        noise = sqrt(exact*(1-exact)/(len(trials)*p.RES[r][2]))
        peak = max(abs(mean([sum(x["bins"][j]["sampled"]) for x in trials])-sum(a["main"]))
                   for j,a in enumerate(trials[0]["bins"]))
        check[key] = dict(sampled=rate,exact=exact,binomial_se=noise,port_error=peak)
        if abs(exact-rate)>6*noise+1.e-6 or peak>3/sqrt(len(trials)*p.RES[r][2]):
            flags.append(key)
    for n in p.ORDERS:
        configurations = [(d,w,j,L) for (a,d,w),j,L in product(BASE,range(len(p.CUTS)),p.LIFE) if a==n]
        buckets = {k:[] for k in ("silent","missed","both")}
        for d,w,j,L in configurations:
            for r in p.RES:
                a = parts(groups[n,d,w,r],j,L)
                b = parts(groups[2,1000,w,r],j,L)
                for mode in buckets:
                    record = evaluate(a,b,mode,pts[str(n)])
                    label = f"{n}/{d}/{w}/{j}/{L}/{mode}"
                    if r=="lo":
                        central[label] = record
                        continue
                    co = central[label]
                    diff = {k:abs(record[k]-co[k]) for k in ("count","contrast","amplitude")}
                    if n>=30:
                        diff["clock"] = abs(record["clock"]-co["clock"])
                    record.update(refinement=diff,label=label)
                    buckets[mode].append(record)
                    if d==1000 and w==2 and j==4 and L==75:
                        examples[f"{n}/{mode}"] = record
        for mode,items in buckets.items():
            summ = {}
            for k in ("count","contrast","amplitude","count_pull","contrast_pull","count_se","contrast_se",
                      "clock","clock_pull","missed","scattered","single_port_at_minus_46_5_us"):
                if items[0][k] is None:
                    continue
                a,b = min(items,key=lambda q:q[k]),max(items,key=lambda q:q[k])
                summ[k] = [a[k],b[k]]
                summ[k+"_settings"] = [a["label"],b["label"]]
            summ["refinement"] = {k:max(a["refinement"][k] for a in items) for k in items[0]["refinement"]}
            summ["count_and_contrast"] = [a["label"] for a in items
                                      if abs(a["count_pull"])<=2 and abs(a["contrast_pull"])<=2]
            summ["count_passes"] = sum(abs(a["count_pull"])<=2 for a in items)
            summ["contrast_passes"] = sum(abs(a["contrast_pull"])<=2 for a in items)
            summ["settings"] = len(items)
            summ["min_minus_3se"] = {k:min(a[k]-3*a[k+"_se"] for a in items) for k in ("count","contrast")}
            summary[f"{n}/{mode}"] = summ
    return dict(inputs=ids,sources=SOURCES,grid=GRID,flags=flags,tests=tests,checks=check,
                cuts=p.CUTS,settings=p.RES,results=summary,examples=examples,observations=pts)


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
