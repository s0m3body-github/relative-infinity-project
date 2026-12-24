"""Historical extrapolation and field-star controls, without orbital decay selection."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
from rip_queue.data import sha
from rip_queue.science import work, evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .common import DATA, RESULTS, SOURCES, model, paired, partition

GRID = dict(part=["archive","ref","star2","star3","star4","target","tests"])
INPUTS = {**SOURCES, "controls":sha(Path(__file__))}


def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def replay():
    model()
    from gravity.compact_binary.j0651.secondary.quadrature import holdout
    out = work()/"scratch"/"historical"
    out.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(DATA,out/DATA.name)
    holdout.run(out)
    old, new = (json.loads((root/"held-cycles.json").read_bytes()) for root in (RESULTS,out))
    for k in ("training","held","held_cycles"):
        if old[k] != new[k]:
            raise ArithmeticError(k)
    a,b = (table(root/"cycle-predictions.csv") for root in (RESULTS,out))
    same = ("filename","cycle","band","sample")
    if len(a)!=690 or len(b)!=690 or any(r[k]!=s[k] for r,s in zip(a,b) for k in same):
        raise ArithmeticError("cycle membership")
    changes = {}
    for key, line in old["fits"].items():
        shift = [float(r[key])-float(s[key]) for r,s in zip(a,b) if r["sample"]=="held"]
        changes[key] = dict(max_flux=max(map(abs,shift)), archived=line["held_chi2"],
                            current=new["fits"][key]["held_chi2"],
                            delta=new["fits"][key]["held_chi2"]-line["held_chi2"])
    ok = len(changes)==6 and all(q["max_flux"]<1e-5 and abs(q["delta"])<.001 for q in changes.values())
    return dict(held=new["held"], train=new["training"], changes=changes, verified=ok)


def instrument(name):
    g = model()
    base = g.Photometry(DATA)
    rows = table(DATA)
    def col(k):
        return np.array([float(r[k]) for r in rows])
    def flux(star, radius):
        if star=="ensemble":
            return sum(flux(j,radius) for j in (2,3,4))
        return col(f"flux_{star}_{radius}")
    def nuisance():
        return np.column_stack([v*(base.block==j) for j in range(len(base.groups))
                                for v in (np.ones(len(rows)),base.drift)])
    def predict(values, design, good, normalize):
        residual = np.full(len(rows),np.nan)
        for fold in range(4):
            train, test = partition(base,fold)
            train, test = train & good, test & good
            y = values.copy()
            if normalize:
                for j in np.unique(base.block):
                    group = base.block==j
                    y[group] /= np.median(y[train & group])
            coef,_,rank,_ = np.linalg.lstsq(design[train],y[train],rcond=None)
            if rank!=design.shape[1]:
                raise ArithmeticError("instrument regression rank")
            residual[test] = y[test]-design[test]@coef
        return residual
    def describe(res, mask):
        return dict(rms=float(np.mean(res[mask]**2)**.5),mean=float(res[mask].mean()),
                    rms_night={str(n):float(np.mean(res[mask & (base.night==n)]**2)**.5)
                               for n in np.unique(base.night)})
    target = name=="target"
    num, den = (0,1) if target else ((1,"ensemble") if name=="ref" else (int(name[-1]),1))
    radii = ("5","7") if target else ("3.5","5","7")
    good = base.use.copy()
    for r in radii:
        for j in (num,den,"ensemble"):
            f = flux(j,r)
            good &= np.isfinite(f) & (f>0)
    ratio = {r:np.divide(flux(num,r),flux(den,r),out=np.ones(len(rows)),where=good) for r in radii}
    X = nuisance()
    if target:
        y = np.log(ratio["7"]/ratio["5"])
        concentration = np.log(np.divide(flux("ensemble","7"),flux("ensemble","5"),
                                         out=np.ones(len(rows)),where=good))
        Z = np.column_stack([X,concentration,col("airmass"),col("target_minus_ref_x"),
                             col("target_minus_ref_y")])
        residuals = {k:predict(y,x,good,False) for k,x in (("drift",X),("corrected",Z))}
        a,b = "drift","corrected"
    else:
        residuals = {r:predict(y,X,good,True) for r,y in ratio.items()}
        a,b = "5","7"
    stats = {k:describe(v,good) for k,v in residuals.items()}
    if target:
        # Project the held correction residual onto a finite-shutter harmonic.
        arg = 4*np.pi*base.phase
        for key,res in residuals.items():
            for band in ("g","r"):
                m = good & (base.filter==band)
                cs = np.column_stack([np.cos(arg),np.sin(arg)])*np.sinc(2*base.width)[:,None]
                M = np.column_stack([X,cs])[m]
                M = M[:,np.any(M!=0,axis=0)]
                stats[key][band+"_cos_sin"] = np.linalg.lstsq(M,res[m],rcond=None)[0][-2:].tolist()
    delta = (residuals[b][good]**2-residuals[a][good]**2)
    return dict(used=int(good.sum()), omitted=base.names[~good].tolist(), stats=stats,
                contrast=b+" minus "+a, paired=paired(delta,base.cycle[good],base.night[good]))


def tests():
    groups = ["simulator.test_"+k for k in ("j0651_quadrature","j0651_secondary",
              "binary_impedance","eclipse_shape","stellar_overlap","binary_delay")]
    proc = subprocess.run([sys.executable,"-S","-m","unittest",*groups],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,text=True)
    print(proc.stdout,flush=True)
    proc.check_returncode()
    return dict(groups=groups,report=proc.stdout[-500:])


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        row = tests() if part=="tests" else replay() if part=="archive" else instrument(part)
        evidence("reading",dict(parameters=dict(part=part),sources=INPUTS,row=row))
        verdict("diagnostic")
    else:
        packets, ids = collect("gemini-control",GRID,lambda r:r["sources"]==INPUTS)
        results = {p:packets[p,]["row"] for p in GRID["part"]}
        evidence("summary",dict(inputs=ids,sources=INPUTS,results=results))
        verdict("diagnostic" if results["archive"]["verified"] else "gap")
