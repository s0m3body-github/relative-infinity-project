"""Fit on five Williams controls or the original 100 eV beam, then score held data."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import cache
import itertools
import json
from pathlib import Path
import platform

import numpy as np
import scipy
from scipy.optimize import least_squares
from scipy.stats import qmc

from .backward_comparison import intervals
from .data import save, sha
from .exchange_moments import selected
from .matrix_search import Detector, DIMENSIONS
from .matrix_transfer import forecast


FAMILIES = ("spin-exchange", "spin-node", "triplet-node", "angular-gradient")
CAPS = (1, 2, 4, 8)
SHARDS = 16
POWER = 17
PROTOCOLS = ("five-angles", "calibration-beam")


@cache
def packet(model, energy, root=Path("satellite-inputs")):
    name = f"{model}-{energy:g}.json"
    entry = json.loads((root / "manifest.json").read_bytes())[name]
    path = root / name
    if sha(path) != entry["sha256"]:
        raise ValueError(f"Unverified detector {name}")
    envelope = json.loads(path.read_bytes())
    d = envelope["files"]["matrix-detector.json"]["data"]
    if (envelope["run"]["id"], d["model"], d["energy"]) != (entry["run"], model, energy):
        raise ValueError(f"Unexpected detector {name}")
    return d


@cache
def training(protocol):
    detectors = []
    rows = []
    for model in (("34", "36") if protocol == "five-angles" else ("34",)):
        energy = 54.4 if protocol == "five-angles" else 100.0
        d = packet(model, energy)
        if protocol == "five-angles":
            indices = selected(d["rows"], *intervals(d["rows"]), "controls")
            use = [d["rows"][i] for i in indices if d["rows"][i]["angle"] != 90]
            if len(use) != 5:
                raise ValueError("Expected five non-90-degree controls per target")
        else:
            use = [r for r in d["rows"] if r["panel"] == "helium-normalized excitation"]
            if len(use) != 25:
                raise ValueError("Expected the original 25 calibration measurements")
        rows.extend(use)
        detectors.append(Detector(d, use))
    lo, hi = intervals(rows)
    observed = np.asarray([r["data"]["observed"] for r in rows])
    return detectors, observed, lo, hi


def fit(job):
    protocol, family, cap, shard = job
    detectors, observed, lo, hi = training(protocol)
    dimension = DIMENSIONS[family]
    # J=2 has three times the coefficient for angular-gradient. These four
    # families have no other sector whose operator norm exceeds the box cap.
    limit = cap / 3 if family == "angular-gradient" else float(cap)

    def residual(p):
        delta = np.hstack([d.predict(family, p) for d in detectors]) - observed
        return delta / np.where(delta >= 0, hi - observed, observed - lo)

    def score(p):
        r = residual(p)
        if protocol == "five-angles":
            return np.max(abs(r), axis=1)
        return np.mean(r * r, axis=1)

    def refine(p):
        r = residual(p)[0]
        if protocol == "five-angles":
            return np.sign(r) * np.maximum(abs(r) - 1, 0)
        return r

    # Identical design across caps and protocols, independently scrambled per shard.
    sampler = qmc.Sobol(dimension, scramble=True, seed=86731 + shard)
    candidate = np.zeros(dimension)
    best = float(score(candidate)[0])
    for _ in range(2 ** (POWER - 9)):
        points = (2 * sampler.random(512) - 1) * limit
        costs = score(points)
        index = costs.argmin()
        if costs[index] < best:
            best, candidate = float(costs[index]), points[index].copy()
    grid = best
    opt = least_squares(refine, candidate, bounds=(-limit, limit), max_nfev=160)
    refined = float(score(opt.x)[0])
    if refined < best:
        best, candidate = refined, opt.x
    return dict(job=list(job), trials=2**POWER, grid=grid, score=best,
                strengths=candidate.tolist())


def destination(root, job):
    return root / ("-".join(map(str, job)) + ".json")


def work(args):
    job, out, release = args
    path = destination(out, job)
    if path.exists():
        old = json.loads(path.read_bytes())
        if old.get("release") != release or old.get("job") != list(job):
            raise ValueError(f"Incompatible checkpoint {path}")
        return
    result = fit(job)
    save(path, dict(release=release, **result))


def score_winners(records, protocol):
    winners = {}
    source = ("34", 100.0) if protocol == "calibration-beam" else ("five-angles", 54.4)
    for family, cap in itertools.product(FAMILIES, CAPS):
        group = [r for r in records if r["job"][1:3] == [family, cap]]
        winners[f"{family}-{cap}"] = min(group, key=lambda r: (r["score"], r["job"][3]))
    # Break ties before any held reading is evaluated.
    chosen = min(winners, key=lambda name: (winners[name]["score"], name))
    cal = dict(model=source[0], energy=source[1])
    tests = {}
    for name, winner in winners.items():
        family = winner["job"][1]
        cal["best"] = {family: {"strengths": winner["strengths"]}}
        tests[name] = {}
        names = sorted(json.loads(Path("satellite-inputs/manifest.json").read_bytes()))
        for filename in names:
            model, beam = Path(filename).stem.split("-")
            energy = float(beam)
            tests[name][f"{model}-{energy:g}"] = forecast(
                packet(model, energy), cal, calibration=source
            )
    return dict(selected_by_training=chosen, winners=winners, transfers=tests)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", choices=PROTOCOLS)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, required=True)
    args = parser.parse_args()
    release = Path("satellite-release.sha256").read_text().strip()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    jobs = list(itertools.product([args.protocol], FAMILIES, CAPS, range(SHARDS)))
    head = dict(release=release, host=platform.node(), python=platform.python_version(),
                numpy=np.__version__, scipy=scipy.__version__, protocol=args.protocol,
                input_manifest=sha("satellite-inputs/manifest.json"), shards=len(jobs),
                samples_per_shard=2**POWER, workers=args.workers)
    save(out / "campaign.json", head)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for _ in pool.map(work, ((job, out, release) for job in jobs)):
            pass
    records = [json.loads(destination(out, job).read_bytes()) for job in jobs]
    result = score_winners(records, args.protocol)
    save(out / "summary.json", dict(**head, **result))
    print(f"Finished {len(records)} shards on {platform.node()}", flush=True)


if __name__ == "__main__":
    main()
