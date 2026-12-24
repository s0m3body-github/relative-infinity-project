"""Sample a shared real symmetric interaction close to resolved scattering resonances."""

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
from .interior_intervals import decode
from .matrix_search import Detector
from .matrix_transfer import forecast
from .satellite_hydrogen import packet, destination
from .shape_amplitudes import rows_for
from .shape_panel import MODELS
from .parallel_reductions import parents
from .science import evidence, verdict

POWER = 19
SHARDS = 96
CAPS = (2, 8)
FOCUS = ("p", "pd", "spd")


def offset(u):
    v = 2*u-1
    return np.where(v >= 0, 1, -1) * 10**(-6 + 6*abs(v))


def propose(u, greens, cap, focus):
    # The archived atom supplies a coordinate origin only. The resulting K is
    # identical on the two atoms, even when their Green matrices differ.
    p = (2*u-1)*cap
    start = 0
    for j, spin in ((0,1),(1,0),(1,1),(2,0),(2,1)):
        size = 1 if j == 2 else 3
        v = u[:,start:start+size]
        if "spd"[j] in focus:
            g = greens[j][spin]
            if j == 2:
                p[:,start] = 1/(offset(v[:,0])-g[0,0])
            else:
                angle = np.pi*v[:,2]
                co, si = np.cos(angle), np.sin(angle)
                h, k = offset(v[:,0]), offset(v[:,1])
                a = h*co*co+k*si*si-g[0,0]
                b = h*si*si+k*co*co-g[1,1]
                c = (h-k)*si*co-(g[0,1]+g[1,0])/2
                det = a*b-c*c
                p[:,start:start+3] = np.column_stack((b/det,a/det,-c/det))
        start += size
    return p[np.isfinite(p).all(axis=1) & (abs(p)<=cap).all(axis=1)]


@cache
def preparation(protocol, anchor):
    return make_preparation(protocol, anchor, [packet(m,54.4) for m in MODELS])


def make_preparation(protocol, anchor, records):
    if tuple(r["model"] for r in records) != MODELS or any(r["energy"]!=54.4 for r in records):
        raise ValueError("Both original Williams targets are required")
    panel = {"pole-eight":"eight","pole-priority":"priority","hold-two-angles":"priority"}[protocol]
    detectors, rows = [], []
    for record in records:
        use = rows_for(record, panel)
        if protocol == "hold-two-angles":
            use = [r for r in use if r["angle"] not in (60,90)]
        detectors.append(Detector(record,use))
        rows.extend(use)
    greens = [decode(s["green"]).real for s in records[MODELS.index(anchor)]["sectors"]]
    obs = np.array([r["data"]["observed"] for r in rows])
    return detectors, greens, obs, *intervals(rows)


def fit(job, power=POWER, prepared=None):
    protocol, anchor, cap, focus, shard = job
    detectors, greens, obs, lo, hi = prepared if prepared is not None else preparation(protocol,anchor)
    def residual(p):
        delta = np.hstack([d.predict("spin-matrix",p) for d in detectors])-obs
        return delta/np.where(delta>=0,hi-obs,obs-lo)
    sampler = qmc.Sobol(11,scramble=True,seed=917483+shard)
    winner = np.zeros(11)
    best = float(np.max(abs(residual(winner))))
    accepted = passes = 0
    batch = min(512,2**power)
    for _ in range(2**power//batch):
        p = propose(sampler.random(batch),greens,cap,focus)
        if not len(p):
            continue
        scores = np.max(abs(residual(p)),axis=1)
        accepted += len(p)
        passes += int(np.sum(scores<=1))
        i = scores.argmin()
        if scores[i] < best:
            best, winner = float(scores[i]), p[i].copy()
    grid = best
    def objective(p):
        r = residual(p)[0]
        return np.sign(r)*np.maximum(abs(r)-.9,0)
    opt = least_squares(objective,winner,bounds=(-cap,cap),max_nfev=240)
    score = float(np.max(abs(residual(opt.x))))
    if score < best:
        best, winner = score,opt.x
    return dict(job=list(job),proposals=2**power,accepted=accepted,sampled_passes=passes,
                grid=grid,score=best,strengths=winner.tolist(),signed_widths=residual(winner)[0].tolist(),
                optimizer_status=int(opt.status))


def work(args):
    job,out,release = args
    path = destination(out,job)
    if path.exists():
        r = json.loads(path.read_bytes())
        if r["release"] != release or r["job"] != list(job):
            raise ValueError("Mismatched resonance checkpoint")
        return
    save(path,dict(release=release,**fit(job)))


def main(protocol,out,workers):
    if protocol not in ("pole-eight","pole-priority"):
        raise ValueError(protocol)
    release = Path("satellite-release.sha256").read_text().strip()
    out.mkdir(exist_ok=True,parents=True)
    jobs = [(protocol,a,c,f,s) for s,a,c,f in itertools.product(range(SHARDS),MODELS,CAPS,FOCUS)]
    head = dict(release=release,protocol=protocol,shards=len(jobs),profile=False,workers=workers,
                proposals_per_shard=2**POWER,input_manifest=sha("satellite-inputs/manifest.json"))
    save(out/"campaign.json",head)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for _ in pool.map(work,((j,out,release) for j in jobs)):
            pass
    results = [json.loads(destination(out,j).read_bytes()) for j in jobs]
    chosen = min(results,key=lambda r:(r["score"],tuple(r["job"])))
    cal = dict(model="joint",energy=54.4,best={"spin-matrix":chosen})
    tests = {}
    for filename in sorted(json.loads(Path("satellite-inputs/manifest.json").read_bytes())):
        m,e = Path(filename).stem.split("-")
        tests[Path(filename).stem] = forecast(packet(m,float(e)),cal,calibration=("joint",54.4))
    save(out/"summary.json",dict(**head,chosen=chosen,transfers=tests,
                                 accepted=sum(r["accepted"] for r in results),
                                 sampled_passes=sum(r["sampled_passes"] for r in results)))


BRAIN_SHARDS = 16
BRAIN_POWER = 21


def brain(mode, args):
    protocol = "hold-two-angles"
    if mode == "search":
        anchor, cap, focus, shard = args
        packets, hashes = parents("hydrogen-matrix-detector")
        records = sorted((f["matrix-detector.json"] for _,f in packets), key=lambda r:r["model"])
        prep = make_preparation(protocol,anchor,records)
        result = fit((protocol,anchor,int(cap),focus,int(shard)),power=BRAIN_POWER,prepared=prep)
        result["training_angles"] = [d.angles for d in prep[0]]
        result["training_counts"] = [len(d.rows) for d in prep[0]]
    elif mode == "freeze":
        packets, hashes = parents("hydrogen-pole-search")
        group = [f["pole-search.json"] for _,f in packets]
        expected = set(itertools.product([protocol],MODELS,CAPS,FOCUS,range(BRAIN_SHARDS)))
        if {tuple(r["job"]) for r in group} != expected or len(group)!=len(expected):
            raise ValueError("Missing resonance calibration")
        chosen = min(group,key=lambda r:(r["score"],tuple(r["job"])))
        result = dict(model="joint",energy=54.4,best={"spin-matrix":chosen},protocol=protocol,
                      proposals=sum(r["proposals"] for r in group),
                      accepted=sum(r["accepted"] for r in group))
    else:
        raise ValueError(mode)
    evidence("pole-"+mode,dict(inputs=hashes,**result))
    verdict("diagnostic")


if __name__ == "__main__":
    mode,*args = sys.argv[1:]
    if mode == "satellite":
        protocol,out,workers = args
        main(protocol,Path(out),int(workers))
    else:
        brain(mode,args)
