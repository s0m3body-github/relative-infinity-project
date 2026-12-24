"""Find example 90-degree predictions compatible with the original training data."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import cache
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from rip_queue.data import sha, save
from rip_queue.matrix_search import Detector
from rip_queue.satellite_hydrogen import packet, training


@cache
def angle_detector(model):
    p = packet(model, 54.4)
    row, = (r for r in p["rows"] if (r["angle"], r["channel"]) == (90, "s_over_p"))
    return Detector(p, [row])


def profile(task):
    record, sign, limit, directory = task
    protocol, family, cap, shard = record["job"]
    path = directory / f"{family}-{cap}-{shard}-{sign}.json"
    if path.exists():
        return json.loads(path.read_bytes())
    detectors, obs, lo, hi = training(protocol)
    start = np.asarray(record["strengths"])
    box = cap / 3 if family == "angular-gradient" else cap

    def values(p):
        trial = np.atleast_2d(p)
        delta = np.hstack([d.predict(family, trial) for d in detectors]) - obs
        residual = delta / np.where(delta >= 0, hi - obs, obs - lo)
        ratios = np.hstack([angle_detector(model).predict(family, trial) for model in ("34", "36")])
        objective = sign * ratios.mean(axis=1)
        if protocol == "five-angles":
            # Use two smooth sides per reading. Fit every original interval.
            slack = np.hstack((limit - residual, limit + residual))
        else:
            slack = limit - np.mean(residual * residual, axis=1, keepdims=True)
        return np.column_stack((objective, slack))

    # Different constraints share a relatively expensive detector evaluation.
    # Evaluate all finite-difference columns together and share them with SLSQP.
    @cache
    def bundle(coords):
        p = np.asarray(coords)
        steps = np.where(p < box - 1e-6, 1e-7, -1e-7)
        batch = np.vstack((p, p + np.diag(steps)))
        data = values(batch)
        jacobian = ((data[1:] - data[0]) / steps[:, None]).T
        return data[0], jacobian

    def objective(p):
        v, j = bundle(tuple(p))
        return v[0], j[0]

    def slack(p):
        return bundle(tuple(p))[0][1:] - 1e-7

    opt = minimize(objective, start, jac=True, method="SLSQP",
                   bounds=[(-box, box)] * len(start),
                   constraints=[dict(type="ineq", fun=slack, jac=lambda p: bundle(tuple(p))[1][1:])],
                   options=dict(maxiter=120, ftol=1e-10))
    best = None
    for candidate in (start, opt.x):
        v = values(candidate)[0]
        # Record actual margins. Credit only points inside the stated budget.
        if np.min(v[1:]) < 0 or np.max(abs(candidate)) > box:
            continue
        if best is None or v[0] < best["objective"]:
            ratios = {model:float(angle_detector(model).predict(family, candidate)[0, 0])
                      for model in ("12", "34", "36", "angular", "radial")}
            best = dict(objective=float(v[0]), minimum_slack=float(min(v[1:])),
                        strengths=candidate.tolist(), ratio_90=ratios)
    out = dict(job=record["job"], sign=sign, fit=best, optimizer_status=int(opt.status))
    save(path, out)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, required=True)
    args = parser.parse_args()
    root = args.directory
    reference = json.loads((root / "summary.json").read_bytes())
    protocol = reference["protocol"]
    winner = reference["winners"][reference["selected_by_training"]]
    bound = 1.0 if protocol == "five-angles" else 1.01 * winner["score"]
    code = sha(__file__)
    directory = root / ("profile-" + code)
    directory.mkdir(exist_ok=True)
    records = [json.loads(p.read_bytes()) for p in sorted(root.glob(f"{protocol}-*.json"))]
    if len(records) != reference["shards"] or any(r["release"] != reference["release"] for r in records):
        raise ValueError("Incomplete or inconsistent first-stage receipts")
    tasks = [(r, s, bound, directory) for r in records for s in (-1, 1)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        results = list(pool.map(profile, tasks))
    endpoints = {}
    for sign, label in ((1, "low"), (-1, "high")):
        feasible = [r for r in results if r["sign"] == sign and r["fit"] is not None]
        if feasible:
            endpoints[label] = min(feasible, key=lambda x: x["fit"]["objective"])
    save(root / "profile-summary.json", dict(code=code, first_stage=sha(root / "summary.json"),
         protocol=protocol, limit=bound, endpoints=endpoints, trials=results))
