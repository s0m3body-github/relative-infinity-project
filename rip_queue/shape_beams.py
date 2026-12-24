"""Measure whether a common in-collision interaction transfers across hydrogen beams."""

from concurrent.futures import ProcessPoolExecutor
from functools import cache
import itertools
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import qmc
from .backward_comparison import intervals
from .data import save, sha
from .exchange_moments import selected
from .matrix_search import Detector, couplings
from .matrix_transfer import forecast
from .satellite_hydrogen import packet, destination
from .shape_panel import MODELS, training_rows
from .shape_poles import propose
from .interior_intervals import decode

BACKWARD_TARGETS = {"joint-four": (*MODELS, "angular", "radial"),
                    "reserve-angular": (*MODELS, "radial"),
                    "reserve-radial": (*MODELS, "angular")}
PANELS = {"backward": tuple(BACKWARD_TARGETS), "repair": ("eight-fifty","eight-fifty-low"),
          "calibration": ("hundred","hundred-low"),
          "absolute-140": ("absolute-140",), "hold-140": ("hold-140",)}
ENERGIES = {**dict.fromkeys(BACKWARD_TARGETS, (54.4,50)), "eight-fifty": (54.4,50), "eight-fifty-low": (54.4,50,16.5),
            "hundred": (100,), "hundred-low": (100,16.5), "absolute-140": (54.4,50), "hold-140": (54.4,50)}
BACKWARD_SEARCHES = ("backward", "absolute-140", "hold-140")
LAW = ("constant","constant-transit-phase")
CAPS = (2,8)
CHARTS = ("pd","spd","tangent")
SHARDS = 96
POWER = 21


@cache
def candidates():
    return json.loads(Path(__file__).with_name("shape_beam_seeds.json").read_bytes())


def scale(law, energy):
    if law not in LAW:
        raise ValueError(law)
    return 1.0 if law == "constant" else np.sqrt(energy/54.4)


def targets(panel):
    if panel in ("absolute-140", "hold-140"):
        return BACKWARD_TARGETS["joint-four"]
    return BACKWARD_TARGETS.get(panel, MODELS)


def start_point(protocol, law):
    if protocol == "absolute-140":
        return np.array(json.loads(Path(__file__).with_name("backward_joint_witness.json").read_bytes())["strengths"])
    if protocol == "backward":
        seeds = json.loads(Path(__file__).with_name("shape_beam_witnesses.json").read_bytes())
        return np.array(seeds[law]["strengths"])
    if protocol == "repair":
        return np.array(candidates()["eight"]["strengths"])
    if protocol not in ("calibration", "hold-140"):
        raise ValueError(protocol)
    p = np.array([candidates()["hundred"]["strengths"]])
    entries = []
    for j in range(3):
        ks = couplings("spin-exchange",p,j)[0]
        for s,k in enumerate(ks):
            if (j,s) == (0,0):
                continue
            entries.extend([k[0,0]] if j==2 else [k[0,0],k[1,1],k[0,1]])
    return np.array(entries)/scale(law,100)


def use_rows(record):
    rows = record["rows"]
    energy = record["energy"]
    if energy == 54.4:
        return training_rows(record,"joint-eight")
    if energy == 50:
        if len(rows)!=28 or any(r["panel"]!="absolute excitation" for r in rows):
            raise ValueError("Missing the 28 published excitation measurements")
        return rows
    if energy == 100:
        result = [r for r in rows if r["panel"]=="helium-normalized excitation"]
        if len(result)!=25:
            raise ValueError("Missing calibration readings")
        return result
    if energy != 16.5:
        raise ValueError(energy)
    ids = selected(rows,*intervals(rows),"priority")
    if len(ids)!=30:
        raise ValueError("Missing spectroscopic controls")
    return [rows[i] for i in ids]


def backward_rows(panel, rows, focal):
    if panel == "hold-140":
        return [r for r in focal if r["angle"] != 140]
    if panel == "absolute-140":
        panels = {"summed", "2s method 1", "2s method 2", "2p"}
        absolute = [r for r in rows if r["angle"] == 140 and r["panel"] in panels]
        if len(absolute) != len(panels) or {r["panel"] for r in absolute} != panels:
            raise ValueError("Missing or repeated 140 degree absolute reading")
        return [*focal, *absolute]
    return focal


@cache
def prepare(panel):
    detectors, rows = [], []
    for e,m in itertools.product(ENERGIES[panel], targets(panel)):
        d = packet(m,e)
        use = use_rows(d)
        if e == 54.4:
            use = backward_rows(panel, d["rows"], use)
        detectors.append((e,Detector(d,use)))
        rows.extend(use)
    return detectors, np.array([r["data"]["observed"] for r in rows]), *intervals(rows)


def fit(job,power=POWER):
    protocol,panel,law,cap,chart,shard = job
    if panel not in PANELS[protocol]:
        raise ValueError("Incompatible beam selection")
    detectors,obs,lo,hi = prepare(panel)
    def residual(p):
        delta = np.hstack([d.predict("spin-matrix",p*scale(law,e)) for e,d in detectors])-obs
        return delta / np.where(delta>=0,hi-obs,obs-lo)

    center = start_point(protocol,law).clip(-cap,cap)
    best = float(np.max(abs(residual(center))))
    if np.max(abs(residual(np.zeros(11)))) < best:
        center = np.zeros(11)
        best = float(np.max(abs(residual(center))))
    models = targets(panel)
    anchor = models[shard % len(models)]
    beam = ENERGIES[panel][0]
    greens = [decode(s["green"]).real for s in packet(anchor,beam)["sectors"]]
    sampler = qmc.Sobol(12, scramble=True, seed=705679+shard)
    accepted = passes = 0
    batch = min(512,2**power)
    blocks = 2**power//batch
    for b in range(blocks):
        u = sampler.random(batch)
        # Recompute the local sensitivity in four stages. In flat directions a
        # larger coefficient displacement can leave the training readings intact.
        if chart == "tangent":
            if b % max(1,blocks//4)==0:
                origin = center.copy()
                step = 1e-6
                perturb = np.eye(11)*step
                jac = ((residual(origin+perturb)-residual(origin-perturb))/(2*step)).T
                _,sv,vt = np.linalg.svd(jac,full_matrices=False)
                axes = (1/np.maximum(sv,.1))[:,None]*vt
            p = origin + ((2*u[:,:11]-1) @ axes) * (10**(-3+5*u[:,11,None]))
            p = p[(abs(p)<=cap).all(axis=1)]
        else:
            factor = scale(law,beam)
            p = propose(u[:,:11],greens,cap*factor,chart)/factor
        if not len(p):
            continue
        scores = np.max(abs(residual(p)),axis=1)
        accepted += len(p)
        passes += int(np.sum(scores<=1))
        i = scores.argmin()
        if scores[i] < best:
            best, center = float(scores[i]),p[i].copy()
    grid = best
    def objective(p):
        r = residual(p)[0]
        return np.sign(r)*np.maximum(abs(r)-.92,0)
    opt = least_squares(objective,center,bounds=(-cap,cap),max_nfev=240)
    score = float(np.max(abs(residual(opt.x))))
    if score < best:
        center,best = opt.x,score
    return dict(job=list(job),strengths=center.tolist(),score=best,grid=grid,
                proposals=2**power,accepted=accepted,sampled_passes=passes,
                signed_widths=residual(center)[0].tolist(),optimizer_status=int(opt.status))


def work(args):
    job,out,release = args
    path = destination(out,job)
    if path.exists():
        r = json.loads(path.read_bytes())
        if r["release"]!=release or r["job"]!=list(job):
            raise ValueError("Incompatible checkpoint")
        return
    save(path,dict(release=release,**fit(job, power=19 if job[0] in BACKWARD_SEARCHES else POWER)))


def main(protocol,out,workers):
    release = Path("satellite-release.sha256").read_text().strip()
    out.mkdir(exist_ok=True,parents=True)
    jobs = [(protocol,p,l,c,t,s) for s,p,l,c,t in itertools.product(
        range(48 if protocol in BACKWARD_SEARCHES else SHARDS),PANELS[protocol],LAW,CAPS,CHARTS)]
    head = dict(release=release,protocol=protocol,shards=len(jobs),profile=False,
                workers=workers,proposals_per_shard=2**(19 if protocol in BACKWARD_SEARCHES else POWER),
                input_manifest=sha("satellite-inputs/manifest.json"))
    save(out/"campaign.json",head)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for _ in pool.map(work,((j,out,release) for j in jobs)):
            pass
    results = [json.loads(destination(out,j).read_bytes()) for j in jobs]
    groups = {}
    for panel in PANELS[protocol]:
        for law in LAW:
            group = [r for r in results if r["job"][1:3]==[panel,law]]
            chosen = min(group,key=lambda r:(r["score"],tuple(r["job"])))
            cal = dict(model="joint",energy=54.4,best={"spin-matrix":chosen})
            tests = {}
            for name in sorted(json.loads(Path("satellite-inputs/manifest.json").read_bytes())):
                m,e = Path(name).stem.split("-")
                result = forecast(packet(m,float(e)),cal,calibration=("joint",54.4))
                result["scores"] = {k:v for k,v in result["scores"].items()
                                    if k in ("null","spin-matrix/"+law)}
                tests[Path(name).stem] = result
            groups[panel+"/"+law] = dict(chosen=chosen,transfers=tests)
    save(out/"summary.json",dict(**head,groups=groups,
                                 accepted=sum(r["accepted"] for r in results)))


if __name__ == "__main__":
    _,protocol,out,workers = sys.argv[1:]
    main(protocol,Path(out),int(workers))
