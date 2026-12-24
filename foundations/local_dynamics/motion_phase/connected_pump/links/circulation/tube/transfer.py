"""Compare two distinct 50 ms preparations under the same camera model as Fig. 4a."""
import itertools
import sys
import unittest
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from .... import pump, trials
from . import evolve, camera, study

DEPTHS = {"forward": (20., 30.), "sliding": (0., 40.)}
LABELS = ("small", "nominal", "half", "wide", "weak", "large")


def evaluate(path, x, cloud):
    if len(cloud) != 7:
        raise ValueError("the slope requires an initial image and six cycles")
    obs = camera.observe(x, cloud, 3., 0.)
    pixels = np.array(obs["fitted_centres_px"])
    positions = (pixels[1:]-pixels[0])/camera.PIXEL
    mean = cloud@x/cloud.sum(1)
    fit = trials.fitted(positions)
    return dict(positions=positions.tolist(), fit=fit, endpoint=obs["camera"],
                moment_fit=trials.fitted(mean[1:]-mean[0]), width_px=obs["width_px"],
                end_width_px=obs["end_width_px"], fit_residual_norm=obs["fit_residual_norm"],
                score=pump.score(path, fit))


def run(path, label, solver):
    if path not in DEPTHS or label not in LABELS or solver not in study.SOLVERS:
        raise ValueError("unregistered transfer")
    cfg = study.config(label)
    cfg["depths"] = list(DEPTHS[path])
    n, keep = cfg["n"], cfg["keep"]
    x, trap, short, long = evolve.mesh(n, cfg["radius"], cfg["ratio"], cfg["depths"])
    E, U, w = evolve.initial(trap+short+long, n, keep, cfg["temperature"])
    args = (x, trap+short, cfg["depths"][1], E[:keep], U, n, 50.)
    if solver == "wave":
        image, action, error = evolve.wave(*args, cfg["per_ms"], cycles=6)
    else:
        image, action, error = evolve.local(*args, cfg["limit"], cfg["offset"], cycles=6)
    if error > 2.e-7 or not np.isfinite(image).all() or not np.isfinite(action).all():
        raise ArithmeticError("lost normalization")
    rows = {}
    for key, weights in (("10", w[0]), ("20", w[1]), ("equal", w.mean(0))):
        light = image@weights[:keep]
        current = action@weights[:keep]
        mean = current@x/current.sum(1)
        edge = light[:, abs(x) > cfg["radius"]-2].sum(1)/light.sum(1)
        rows[key] = dict(**evaluate(path, x, light), signed_fit=trials.fitted(mean[1:]-mean[0]),
                         omitted=float(weights[keep:].sum()/weights.sum()),
                         edge=edge.tolist())
    return dict(path=path, label=label, solver=solver, config=cfg, error=error, rows=rows)


def score():
    pkts, hashes = parents("drift-transfer")
    rows = {}
    for params, files in pkts:
        q = files["transfer.json"]
        key = tuple(params[k] for k in ("path", "label", "solver"))
        cfg = study.config(key[1])
        cfg["depths"] = list(DEPTHS[key[0]])
        if key in rows or q["config"] != cfg or any(q[k] != v for k, v in params.items()):
            raise ValueError("calibration mismatch")
        rows[key] = q
    if set(rows) != set(itertools.product(DEPTHS, LABELS, study.SOLVERS)):
        raise ValueError("missing matched detector")
    return dict(inputs=hashes, rows={p: {k: {s: rows[p, k, s] for s in study.SOLVERS}
                                        for k in LABELS} for p in DEPTHS})


def checks():
    from . import test_transfer
    study.checks()
    suite = unittest.defaultTestLoader.loadTestsFromModule(test_transfer)
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise AssertionError("six-cycle camera")


if __name__ == "__main__":
    mode, *args = sys.argv[1:]
    if mode == "trial":
        evidence("transfer", run(*args))
    elif mode == "score":
        checks()
        evidence("summary", score())
    elif mode == "check":
        checks()
        evidence("checks", dict(compiled=evolve.njit is not None))
    else:
        raise ValueError(mode)
    verdict("diagnostic")
