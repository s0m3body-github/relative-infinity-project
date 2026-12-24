"""Fit the Williams absolute yield and angular shape on two atom representations."""

import itertools
from functools import cache
import json
from pathlib import Path
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import minimize
from scipy.stats import qmc

from .backward_comparison import intervals
from .data import save, sha
from .exchange_moments import selected
from .matrix_search import DIMENSIONS, Detector, couplings
from .matrix_transfer import forecast
from .parallel_reductions import parents
from .satellite_hydrogen import destination, packet
from .science import evidence, verdict

PROTOCOLS = ("joint-eight", "hold-absolute", "hold-ratio")
FAMILIES = ("spin-node", "spin-exchange", "triplet-node", "angular-gradient",
            "angular-matrix", "spin-matrix")
CAPS = (2, 8)
SHARDS = 16
POWER = 18
MODELS = ("34", "36")
# This prior solution used the original six readings, before adding the two tests.
SIX_FIT = np.array([1.96631805, 1.98974967, 1.93820349, 1.94102933])


def training_rows(record, protocol):
    if protocol not in PROTOCOLS or record["energy"] != 54.4:
        raise ValueError("Unexpected calibration")
    rows = record["rows"]
    original = list(selected(rows, *intervals(rows), "controls"))
    if len(original) != 6:
        raise ValueError("Missing original six controls")
    for excluded, angle, channel in (("hold-absolute", 90, "two_p"),
                                     ("hold-ratio", 60, "s_over_p")):
        (index,) = [i for i, row in enumerate(rows)
                    if (row["angle"], row["channel"]) == (angle, channel)]
        if protocol != excluded:
            original.append(index)
    return [rows[i] for i in original]


def previous_start(family):
    if family == "spin-node":
        return SIX_FIT.copy()
    if family == "spin-matrix":
        # Express the same six-reading solution in the larger symmetric matrices.
        entries = []
        for j in (0, 1):
            for m in couplings("spin-node", SIX_FIT[None, :], j)[0]:
                entries.extend([m[0, 0], m[1, 1], m[0, 1]])
        return np.array(entries[3:] + SIX_FIT[-2:].tolist())
    return np.zeros(DIMENSIONS[family])


def fit(records, job, power=POWER):
    protocol, family, cap, shard = job
    if tuple(d["model"] for d in records) != MODELS:
        raise ValueError("Both original training targets are required")
    detectors, rows = [], []
    for record in records:
        use = training_rows(record, protocol)
        detectors.append(Detector(record, use))
        rows.extend(use)
    lo, hi = intervals(rows)
    obs = np.array([r["data"]["observed"] for r in rows])

    def residual(points):
        delta = np.hstack([d.predict(family, points) for d in detectors]) - obs
        return delta / np.where(delta >= 0, hi - obs, obs - lo)

    def loss(points):
        return np.max(abs(residual(points)), axis=1)

    n = DIMENSIONS[family]
    sampler = qmc.Sobol(n, scramble=True, seed=152947 + shard)
    initial = previous_start(family)
    best, point = float(loss(initial)[0]), initial
    grid, grid_point = float("inf"), None
    batch = min(512, 2**power)
    for _ in range(2**power // batch):
        points = cap * (2 * sampler.random(batch) - 1)
        scores = loss(points)
        i = scores.argmin()
        if scores[i] < grid:
            grid, grid_point = float(scores[i]), points[i].copy()

    def constraints(z):
        r = residual(z[:-1])[0]
        return np.r_[z[-1] - r, z[-1] + r]

    # The epigraph objective keeps distinguishing feasible fits inside the bands.
    # Start at the grid winner and the earlier solution wherever it embeds exactly.
    starts = [grid_point]
    if family in ("spin-matrix", "spin-node"):
        starts.append(initial)
    statuses = []
    for start in starts:
        value = float(loss(start)[0])
        if value < best:
            best, point = value, start
        opt = minimize(lambda z: z[-1], np.r_[start, value], method="SLSQP",
                       bounds=[(-cap, cap)] * n + [(0, None)],
                       constraints=[dict(type="ineq", fun=constraints)],
                       options=dict(ftol=1e-8, maxiter=150))
        statuses.append(int(opt.status))
        proposal = np.clip(opt.x[:-1], -cap, cap)
        if np.all(np.isfinite(proposal)):
            value = float(loss(proposal)[0])
            if value < best:
                best, point = value, proposal
    signed = residual(point)[0]
    return dict(job=list(job), trials=2**power, score=best, grid=grid,
                strengths=point.tolist(), signed_widths=signed.tolist(),
                training=[(m, r["panel"], r["angle"]) for m, d in zip(MODELS, detectors)
                          for r in d.rows], optimizer_status=statuses)


def family_winner(records, protocol, family, cap):
    expected = {(protocol, family, cap, b) for b in range(SHARDS)}
    if len(records) != SHARDS or {tuple(r["job"]) for r in records} != expected:
        raise ValueError("Missing or repeated shape fits")
    return min(records, key=lambda r: (r["score"], r["job"][-1]))


def nominate(winners, protocol):
    if (len(winners) != len(FAMILIES) * len(CAPS) or
        {(r["job"][0], r["job"][1], r["job"][2]) for r in winners} !=
            set(itertools.product([protocol], FAMILIES, CAPS))):
        raise ValueError("Incomplete shape campaign")
    chosen = min(winners, key=lambda r: (r["score"], tuple(r["job"])))
    family = chosen["job"][1]
    return dict(model="joint", energy=54.4, protocol=protocol, chosen=chosen,
                best={family: chosen}, finalists=winners)


def transfer(record, cal):
    return forecast(record, cal, calibration=("joint", 54.4))


@cache
def satellite_records():
    return [packet(m, 54.4) for m in MODELS]


def work(args):
    job, out, release = args
    path = destination(out, job)
    if path.exists():
        r = json.loads(path.read_bytes())
        if r["release"] != release or r["job"] != list(job):
            raise ValueError("Mismatched shape checkpoint")
    else:
        save(path, dict(release=release, **fit(satellite_records(), job)))


def satellite(protocol, out, workers):
    if protocol not in PROTOCOLS[1:]:
        raise ValueError("Invalid satellite protocol")
    release = Path("satellite-release.sha256").read_text().strip()
    out.mkdir(exist_ok=True, parents=True)
    jobs = list(itertools.product([protocol], FAMILIES, CAPS, range(SHARDS)))
    head = dict(release=release, protocol=protocol, shards=len(jobs), profile=False,
                samples_per_shard=2**POWER, workers=workers,
                input_manifest=sha("satellite-inputs/manifest.json"))
    save(out / "campaign.json", head)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for _ in pool.map(work, ((j, out, release) for j in jobs)):
            pass
    records = [json.loads(destination(out, j).read_bytes()) for j in jobs]
    winners = [family_winner([r for r in records if r["job"][1:3] == [f, c]],
                             protocol, f, c) for f, c in itertools.product(FAMILIES, CAPS)]
    cal = nominate(winners, protocol)
    tests = {}
    for filename in sorted(json.loads(Path("satellite-inputs/manifest.json").read_bytes())):
        model, beam = Path(filename).stem.split("-")
        tests[Path(filename).stem] = transfer(packet(model, float(beam)), cal)
    save(out / "summary.json", dict(**head, nomination=cal, transfers=tests))


def queue(mode, args):
    protocol = PROTOCOLS[0]
    if mode == "fit":
        family, cap, shard = args
        packets, hashes = parents("hydrogen-matrix-detector")
        records = sorted((f["matrix-detector.json"] for _, f in packets), key=lambda r: r["model"])
        result = fit(records, (protocol, family, int(cap), int(shard)))
    elif mode == "freeze":
        family, cap = args
        packets, hashes = parents("hydrogen-shape-fit")
        result = family_winner([f["shape-fit.json"] for _, f in packets], protocol, family, int(cap))
    elif mode == "nominate":
        packets, hashes = parents("hydrogen-shape-freeze")
        result = nominate([f["shape-freeze.json"] for _, f in packets], protocol)
    elif mode == "replay":
        (node,) = args
        path = Path(__file__).resolve().parents[1] / "repo/continuity/shape-satellite-nominations.json"
        nomination = json.loads(path.read_bytes())[node]
        winner = nomination["winner"]
        protocol, family, cap, _ = winner["job"]
        if protocol != {"d1": "hold-absolute", "d2": "hold-ratio"}[node]:
            raise ValueError("Wrong satellite training protocol")
        packets, hashes = parents("hydrogen-matrix-detector")
        records = sorted((f["matrix-detector.json"] for _, f in packets), key=lambda r: r["model"])
        if tuple(r["model"] for r in records) != MODELS:
            raise ValueError("Missing training detector")
        signed = []
        p = np.array(winner["strengths"])
        if np.max(abs(p)) > cap or len(p) != DIMENSIONS[family]:
            raise ValueError("Outside nominated family or coefficient box")
        for record in records:
            rows = training_rows(record, protocol)
            obs = np.array([r["data"]["observed"] for r in rows])
            low, high = intervals(rows)
            delta = Detector(record, rows).predict(family, p)[0] - obs
            signed.extend(delta / np.where(delta >= 0, high-obs, obs-low))
        np.testing.assert_allclose(signed, winner["signed_widths"], rtol=0, atol=1e-8)
        np.testing.assert_allclose(max(abs(v) for v in signed), winner["score"], rtol=0, atol=1e-8)
        result = dict(model=node, energy=54.4, best={family:winner}, **nomination)
    elif mode in ("transfer", "pole-transfer"):
        model, energy = args
        parent = "hydrogen-pole-freeze" if mode == "pole-transfer" else "hydrogen-shape-nominate"
        packets, hashes = parents((parent, "hydrogen-matrix-detector"),
                                  revision_group=lambda p: "model" in p)
        files = {k: v for _, f in packets for k, v in f.items()}
        record = files["matrix-detector.json"]
        if (record["model"], record["energy"]) != (model, float(energy)):
            raise ValueError("Wrong detector")
        result = transfer(record, files["pole-freeze.json" if mode == "pole-transfer" else "shape-nominate.json"])
    else:
        raise ValueError(mode)
    evidence("shape-" + mode, dict(result, inputs=hashes))
    verdict("diagnostic")


if __name__ == "__main__":
    mode, *args = sys.argv[1:]
    if mode == "satellite":
        protocol, out, workers = args
        satellite(protocol, Path(out), int(workers))
    else:
        queue(mode, args)
