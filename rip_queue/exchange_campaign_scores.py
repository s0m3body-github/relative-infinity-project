"""Verify separating inequalities and keep reused experiments in their own panels."""

from collections import Counter
import sys
import numpy as np
from .exchange_moments import measured, selected, inequalities, PAIRS, SCOPES
from .clock_crosslab import FAMILIES, FOLDS
from .matrix_search import PARAMS
from .interior_joint import ENERGIES
from .parallel_reductions import parents
from .science import evidence, verdict


def margin(a, b, receipt):
    for cut in receipt["psd_cuts"]:
        s = cut["spin"]
        v = np.array([complex(*z) for z in cut["vector"]])
        row = np.zeros(12)
        for k, (i, j) in enumerate(PAIRS):
            z = v[i].conj() * v[j]
            row[s * 6 + 2 * k : s * 6 + 2 * k + 2] = (-2 * z.real, 2 * z.imag)
        a = np.vstack((a, row))
        b = np.r_[b, np.vdot(v, v).real]
    y = np.array(receipt["weights"], dtype=np.longdouble)
    if np.min(y) < 0 or abs(sum(y) - 1) > 1e-10:
        raise ValueError("Invalid dual weights")
    return float(-y @ b - np.sum(abs(y @ a)))


def moments():
    packets, hashes = parents(
        ("hydrogen-exchange-moments", "hydrogen-interior-detector"),
        revision_group=lambda p: "scope" in p,
    )
    detectors = {
        p["model"]: measured(f["interior-detector.json"])
        for p, f in packets
        if "scope" not in p
    }
    scores = {}
    for p, f in packets:
        if "scope" not in p:
            continue
        model, scope = p["model"], p["scope"]
        r = f["exchange-moments.json"]
        t = detectors[model]
        if (model, scope) != (r["model"], r["scope"]):
            raise ValueError("Mixed angular evidence")
        ids = selected(*t[:3], scope)
        if list(ids) != r["rows"]:
            raise ValueError("Mismatched angular observations")
        v = None
        if r["status"] == "excluded":
            v = margin(*inequalities(t, ids), r)
            if v <= 1e-7 or abs(v - r["certificate_margin"]) > 1e-8:
                raise ArithmeticError("Unverified separating inequality")
        scores[model + "/" + scope] = dict(
            status=r["status"], verified_margin=v, rows=len(ids)
        )
    if len(scores) != 5 * len(SCOPES):
        raise ValueError("Incomplete angle comparison")
    return dict(inputs=hashes, results=scores)


def clocks():
    packets, hashes = parents("clock-crosslab")
    scores = {}
    for p, f in packets:
        d = f["clock-crosslab.json"]
        k = "/".join(p[n] for n in ("placement", "family", "fold"))
        sc = {}
        for name in ("nominal", "widened"):
            r = d[name]
            sc[name] = dict(
                feasible=r["train_feasible"],
                training=r["training_minimax"],
                joint=r["joint_minimax"],
                max_held_pull=max(abs(v) for v in r["held_pulls"]),
                held=dict(Counter(v["classification"] for v in r["rows"])),
                excluded=[
                    d["rows"][v["row"]]
                    for v in r["rows"]
                    if v["classification"] == "excluded"
                ],
            )
        scores[k] = sc
    if len(scores) != 9 * len(FAMILIES) * len(FOLDS):
        raise ValueError("Missing placement or instrument")
    return dict(inputs=hashes, results=scores)


def matrix():
    packets, hashes = parents("hydrogen-matrix-forecast")
    panels = [f["matrix-forecast.json"] for _, f in packets]
    if {(d["model"], d["energy"]) for d in panels} != {
        (m, e) for m, es in ENERGIES.items() for e in es
    }:
        raise ValueError("Missing beam")
    results = {}
    for name in ["null"] + [
        k + "/" + law for k in PARAMS for law in ("constant", "constant-transit-phase")
    ]:
        rows = {}
        for d in panels:
            if d["blind"]:
                continue
            s = d["scores"][name]
            rows[f"{d['model']}@{d['energy']:g}"] = dict(
                total=s["total"],
                required=d["priority_count"],
                priority=s["priority"],
                lost_protected=d["protected_count"] - s["protected"],
                all_williams=s["williams_selected"],
            )
        results[name] = rows
    return dict(inputs=hashes, results=results)


if __name__ == "__main__":
    mode = sys.argv[1]
    evidence(
        "exchange-summary",
        {"moments": moments, "clock": clocks, "matrix": matrix}[mode](),
    )
    verdict("diagnostic")
