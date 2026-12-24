"""Sensitivity to the prepared cloud, with identical inputs for both solvers."""
import itertools
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from .. import spectral
from . import band, grid, returns, two

TIMES = ("2.5", "5")
MODELS = ("wave", "refined", "fine", "dense")
PHASES = ("0", "-0.007", "0.007")


def wave(ms, ks, origin, model):
    L, steps = (9, 1024) if model == "wave" else (11, 2048)
    rows = [[], []]
    for k in ks:
        H = spectral.matrix("fast", np.array([origin]), k, L)[0][0]
        modes = np.linalg.eigh(H)[1]
        U, D = band.cycle("fast", ms, k, L, steps, origin=origin)
        if np.linalg.norm(band.adj(U)@U-np.eye(len(U))) > 2.e-8:
            raise ArithmeticError("lost unitarity")
        for j in (0, 1):
            rows[j].append(band.trace(modes[:, j], U, D, 2)[0])
    return [dict(position=np.array(row)) for row in rows]


def local(ms, ks, origin, model):
    n = 40 if model == "fine" else 56
    return [returns.block("fast", ms, 2, ks, n, .22, 4, 0., order=j, origin=origin)
            for j in (0, 1)]


def blend(a, b, fraction, model):
    data = {k: (1-fraction)*v+fraction*b[k] for k, v in a.items() if isinstance(v, np.ndarray)}
    return two.read(data, model)


def trial(ms, model, phase):
    source = wave if model in two.WAVES else local
    a, b = source(float(ms), grid.nodes(48), float(phase), model)
    tests = {}
    for case, fraction in (("lowest", 0.), ("mixed", .1), ("excited", 1.)):
        y = blend(a, b, fraction, model)
        item = two.compare(y, two.point(ms))
        changes = []
        for i in (0, 1):
            def half(data):
                return {k: v[i::2] for k, v in data.items() if isinstance(v, np.ndarray)}
            changes.append(abs(blend(half(a), half(b), fraction, model)[1]/2-item["prediction"]))
        item["sampling"] = float(max(changes))
        tests[case] = item
    return dict(ms=ms, model=model, phase=phase, trials=tests)


def score():
    pkts, hashes = parents("drift-loading")
    prior = json.loads(Path(__file__).with_name("fig4-fast.json").read_text())
    rows = {}
    for params, files in pkts:
        q = files["loading.json"]
        key = (q["ms"], q["model"], q["phase"])
        if any(q[k] != v for k, v in params.items()) or key in rows:
            raise ValueError("unmatched launch parameters")
        ms, model, phase = key
        if phase == "0" and model != "dense":
            y = prior["data"]["rows"][ms]["models"][model]["prediction"]
            np.testing.assert_allclose(q["trials"]["lowest"]["prediction"], y, rtol=0., atol=1e-10)
        rows[key] = q["trials"]
    if set(rows) != set(itertools.product(TIMES, MODELS, PHASES)):
        raise ValueError("missing launch")
    out = {ms: {m: {p: rows[ms, m, p] for p in PHASES} for m in MODELS} for ms in TIMES}
    return dict(rows=out, inputs=hashes, prior=prior["run"])


if __name__ == "__main__":
    mode, *args = sys.argv[1:]
    if mode == "score":
        from . import test_loading, test_two, test_band, test_return
        suite = unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(m)
            for m in (test_loading, test_two, test_band, test_return))
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise AssertionError("initial state and image controls")
        evidence("summary", score())
    elif mode == "trial":
        evidence("loading", trial(*args))
    else:
        raise ValueError(mode)
    verdict("diagnostic")
