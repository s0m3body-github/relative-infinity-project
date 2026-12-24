"""Constrain reciprocal hydrogen collision matrices without the 54.4 eV backward readings."""

from pathlib import Path
import sys

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import qmc

from . import progress
from .backward_comparison import intervals
from .matrix_search import Detector
from .parallel_reductions import parents
from .satellite_hydrogen import packet
from .science import dataset, evidence, verdict
from .shape_beams import scale, start_point, use_rows

INPUTS = Path("build/brain-compute/satellites/inputs")
MODELS = ("34", "36", "angular", "radial")
PANELS = ("yields", "polarization", "joint", "other-beams")
FREE = {"singlet-p": (3,4,5), "triplet-p": (6,7,8), "singlet-p-d": (3,4,5,9),
        "fixed-singlet-p": (0,1,2,6,7,8,9,10), "all": tuple(range(11))}
LAWS = ("constant", "constant-transit-phase")
CAPS = (2,8)
TARGETS = ("core", "four")
# Each round uses an independent scrambled sequence and a new local refinement.
POWER = 20
ROUNDS = 16


def target_models(group):
    return {"core": MODELS[:2], "four": MODELS}[group]


def training_rows(record, panel):
    if panel not in PANELS:
        raise ValueError("Unknown training panel")
    energy, rows = record["energy"], record["rows"]
    if energy == 54.4:
        if panel == "other-beams":
            return []
        rows = [r for r in rows if r["angle"] != 140]
        if panel == "joint":
            return rows
        return [r for r in rows if (r["channel"] in ("lam","real","imag")) == (panel == "polarization")]
    if energy in (50,100):
        return use_rows(record)
    if energy == 16.5 and panel in ("joint","other-beams"):
        return rows
    return []


def expand(initial, indices, points):
    points = np.atleast_2d(points)
    p = np.tile(initial, (len(points), 1))
    p[:,indices] = points
    return p


class Calibration:
    def __init__(self, root, group, panel, law):
        self.detectors = []
        rows = []
        self.labels = []
        for m in target_models(group):
            for e in (54.4,50,16.5,100):
                if m not in MODELS[:2] and e in (16.5,100):
                    continue
                chosen = training_rows(packet(m,e,root), panel)
                if chosen:
                    self.detectors.append((scale(law,e), Detector(packet(m,e,root),chosen)))
                    rows.extend(chosen)
                    self.labels.extend((m,e,r["panel"],r["channel"],r["angle"]) for r in chosen)
        self.obs = np.array([r["data"]["observed"] for r in rows])
        lo,hi = intervals(rows)
        self.above,self.below = hi-self.obs,self.obs-lo
        self.initial = start_point("calibration",law)

    def residual(self, vectors):
        y = np.hstack([d.predict("spin-matrix",vectors*s) for s,d in self.detectors])
        diff = y-self.obs
        return diff / np.where(diff >= 0,self.above,self.below)


def search(training, family, cap, seed, power=POWER):
    indices = FREE[family]
    anchor = training.initial[list(indices)].clip(-cap,cap)
    winner = anchor.copy()
    def residual(p):
        return training.residual(expand(training.initial,indices,p))
    best = float(np.max(abs(residual(winner))))
    sampler = qmc.Sobol(len(indices)+1, scramble=True, seed=seed)
    # Half of each block covers the coefficient box. Half probes the best training
    # basin so far on logarithmic length scales. Every proposal stays inside the box.
    batch = min(256,2**power)
    for _ in range(2**power//batch):
        sample = sampler.random(batch)
        x = (2*sample[:,:-1]-1)*cap
        local = sample[:,-1] < .5
        x[local] = np.clip(winner + x[local]*(10**(-5+10*sample[local,-1,None])),-cap,cap)
        loss = np.max(abs(residual(x)),axis=1)
        i = int(loss.argmin())
        if loss[i] < best:
            best,winner = float(loss[i]),x[i].copy()
    def excess(p):
        r = residual(p)[0]
        return np.sign(r)*np.maximum(abs(r)-.92,0)
    opt = least_squares(excess,winner,bounds=(-cap,cap),max_nfev=160)
    if np.max(abs(residual(opt.x))) < best:
        winner = opt.x
    signed = residual(winner)[0]
    return dict(seed=seed,score=float(max(abs(signed))),passes=int(sum(abs(signed)<=1)),
                strengths=expand(training.initial,indices,winner)[0].tolist())


def forecasts(root, law, params):
    out = {}
    for model in (*MODELS,"12"):
        for energy in (54.4,50,16.5,30,100):
            if not (root/f"{model}-{energy:g}.json").exists():
                continue
            d = packet(model,energy,root)
            rows = d["rows"]
            y = Detector(d,rows).predict("spin-matrix",np.array(params)*scale(law,energy))[0]
            lo,hi = intervals(rows)
            within = (lo<=y)&(y<=hi)
            ref = np.array([np.nan if r.get("reference") is None else r["reference"] for r in rows])
            priority = (lo<=ref)&(ref<=hi)
            held = [dict(panel=r["panel"],channel=r["channel"],prediction=float(y[i]),
                         observed=r["data"]["observed"],signed=float(y[i]-r["data"]["observed"]),
                         band=[lo[i],hi[i]],reference=r.get("reference"),passes=bool(within[i]))
                    for i,r in enumerate(rows) if energy==54.4 and r["angle"]==140]
            out[f"{model}-{energy:g}"] = dict(held=held,within=int(sum(within)),total=len(rows),
                                              priority=int(sum(within&priority)),reference=int(sum(priority)))
    return out


def run(root, panel, group, family, law, cap, shard, rounds, power):
    train = Calibration(root,group,panel,law)
    results = []
    for i in range(rounds):
        # Distinct repeat indices within each preparation; paired scrambles across alternatives.
        seed = 120260000 + shard*ROUNDS+i
        results.append(search(train,family,cap,seed,power))
        progress.report(i+1,rounds,"scrambles")
    best = min(results,key=lambda r:(r["score"],r["seed"]))
    return dict(panel=panel,group=group,family=family,law=law,cap=cap,shard=shard,rounds=rounds,
                proposals_per_round=2**power,training_labels=train.labels,finalists=results,
                best=best,forecasts=forecasts(root,law,best["strengths"]))


def reduce_shards(panel,group,family,law,cap,count):
    records, hashes = parents("hydrogen-withheld-wave")
    results = [f["withheld-wave.json"] for _,f in records]
    if (sorted(r["shard"] for r in results)!=list(range(count)) or
        any([r["panel"],r["group"],r["family"],r["law"],r["cap"]]!=[panel,group,family,law,cap]
            for r in results)):
        raise ValueError("Incomplete or mismatched search group")
    winner = min(results,key=lambda r:(r["best"]["score"],r["best"]["seed"]))
    return dict(inputs=hashes,winning_shard=winner["shard"],best=winner["best"],
                forecasts=winner["forecasts"],training_labels=winner["training_labels"],
                eligible=sum(x["score"]<=1 for r in results for x in r["finalists"]),
                scrambles=sum(r["rounds"] for r in results))


if __name__=="__main__":
    action,panel,group,family,law,cap,index = sys.argv[1:]
    if action=="fit":
        shard = int(index)
        rounds,power = (2,15) if shard == 0 else (ROUNDS,POWER)
        result = run(dataset("hydrogen-detectors")/INPUTS,panel,group,family,law,int(cap),shard,rounds,power)
    elif action=="reduce":
        result = reduce_shards(panel,group,family,law,int(cap),int(index))
    else:
        raise ValueError(action)
    evidence("withheld-wave",result)
    verdict("diagnostic")
