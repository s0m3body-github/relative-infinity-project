"""Independently refit the early orbit, predict the held data and replay the score."""

import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag
from scipy.spatial.distance import cdist
from scipy.stats import binomtest

from . import fit, dynamics

DATA = Path(__file__).with_name("data")
PANELS = [(law, case) for case in ("primary", "correlated", "flagged")
          for law in ("exp", "harmonic", "gr")] + [("omitted", "primary")]


def estimate(law, case):
    calibration = fit.Calibration(correlation=0.0 if case == "primary" else 0.55,
                                  keep_confused=case == "flagged")
    model = ("exp", "omitted") if law == "omitted" else (law, "full")
    orbit, frame, predicted, train, _ = dynamics.solve(calibration, *model)
    a = calibration
    observed = np.r_[a.x[~a.a], a.y[~a.a], a.v[~a.b]]
    if (a.a.sum(), a.b.sum(), (~a.a).sum(), (~a.b).sum()) != (40, 96, 6 if case == "flagged" else 5, 19):
        raise ValueError("unexpected observation split")
    return calibration, model, orbit, frame, predicted, observed, train


def resample(fitted, case, block):
    """Regenerate one block of 32 errors. Every synthetic orbit uses its own early data."""
    a, model, start, _, predicted, _, train = fitted
    positions = np.column_stack([a.x, a.y])
    rho = 0.0 if case == "primary" else 0.55
    corr = (1-rho)*np.eye(a.na) + rho*np.exp(-cdist(positions, positions)/28.0)
    cov = block_diag(corr*np.outer(a.sx,a.sx), corr*np.outer(a.sy,a.sy), np.diag(a.sv**2))
    L = np.linalg.cholesky(cov)
    rng = np.random.default_rng([16122026, block])
    errors = []
    original = a.obs
    try:
        for noise in rng.standard_normal((32, len(L))) @ L.T:
            dx, dy, dv = np.split(noise, [a.na, 2*a.na])
            a.obs = train + a.white(dx, dy, dv)
            held = dynamics.solve(a, *model, start=start)[2]
            errors.append(held - predicted - np.r_[dx[~a.a], dy[~a.a], dv[~a.b]])
    finally:
        a.obs = original
    return np.array(errors)


def score(residual, errors):
    split = len(errors) // 2
    cov = np.cov(errors[:split].T)
    stack = np.vstack([residual, errors[split:]])
    q = np.sum(stack * np.linalg.solve(cov, stack.T).T, axis=1)
    count = int(np.sum(q[1:] >= q[0]))
    interval = binomtest(count, split).proportion_ci(confidence_level=0.95)
    return (count + 1)/(split + 1), tuple(interval)


def replay(law, case, rebuild=False):
    key = f"{law}-{case}"
    saved = json.loads((DATA / (key + ".json")).read_text())
    fitted = estimate(law, case)
    _, _, orbit, frame, predicted, observed, _ = fitted
    np.testing.assert_array_equal(observed, saved["observed"])
    signed = predicted - observed
    # Compare in the physical units of each channel, allowing for optimizer variation.
    np.testing.assert_allclose(signed[:-19], saved["signed"][:-19], rtol=0, atol=0.001)
    np.testing.assert_allclose(signed[-19:], saved["signed"][-19:], rtol=0, atol=0.1)
    with gzip.open(DATA / (key + ".jsonl.gz"), "rt") as source:
        blocks = sorted(map(json.loads, source), key=lambda r: r["block"])
    errors = []
    for i, block in enumerate(blocks, 4096):
        if (block["law"], block["case"], block["block"]) != (law, case, i):
            raise ValueError("unexpected simulation block")
        errors.extend(resample(fitted, case, i) if rebuild else block["errors"])
    errors = np.array(errors)
    if errors.shape != (saved["draws"], len(signed)) or not np.isfinite(errors).all():
        raise ValueError("incomplete simulation ensemble")
    tail, interval = score(signed, errors)
    if not rebuild:
        archived = score(np.asarray(saved["signed"]), errors)
        frozen = saved["precision"]["joint"]["frozen"]
        np.testing.assert_allclose(archived[0], frozen["tail"], atol=1e-12)
        np.testing.assert_allclose(archived[1], frozen["conditional95"], atol=1e-10)
    if (tail >= 0.05) != saved["passed"]:
        raise ArithmeticError("joint decision changed")
    return dict(model=key, orbit=orbit.tolist(), frame=frame.tolist(),
                rms_kms=float(np.mean(signed[-19:]**2)**0.5), joint_tail=tail,
                conditional_95=interval, passed=tail >= 0.05, signed=signed.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="include all ten comparisons")
    parser.add_argument("--rebuild", action="store_true", help="refit every simulated orbit too")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    results = [replay(*p, rebuild=args.rebuild) for p in (PANELS if args.all else PANELS[:3]+PANELS[-1:])]
    if args.json:
        print(json.dumps(results, indent=2))
    else:
        for r in results:
            print(f"{r['model']:22} {r['rms_kms']:7.2f} km/s    "
                  f"joint tail {r['joint_tail']:.4f}    {'pass' if r['passed'] else 'gap'}")
