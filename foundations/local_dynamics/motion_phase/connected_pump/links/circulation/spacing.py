"""Hold the four-step rule and positive image fixed as the sites get closer."""
import itertools
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import grid, returns, two

TIMES = ("2.5", "5")
SITES = (56, 80, 112, 160, 224)
CASES = {"base": (.44, 0.), "half": (.22, 0.), "offset": (.44, 10.)}


def margin(ms, y):
    p = two.point(ms)
    return 2*p["sigma"] - abs(y-p["mean"])


def extrapolate(coarse, fine, n, m):
    if not 0 < n < m:
        raise ValueError("need increasing resolutions")
    return fine + (fine-coarse)/((m/n)**2-1)


def probe(ms, n, key):
    limit, offset = CASES[key]
    raw = returns.block("fast", float(ms), 2, grid.nodes(24), n, limit, 4, offset)
    observed = returns.observe(raw)
    p = two.point(ms)
    image = two.compare(observed["image"], p)
    halves = [two.read({k: v[i::2] for k, v in raw.items() if isinstance(v, np.ndarray)},
                       "four")[1]/2 for i in range(2)]
    return dict(ms=ms, sites=str(n), key=key, image=image,
                signed=two.compare(observed["position"], p),
                margin=margin(ms, image["prediction"]),
                sampling=float(max(abs(x-image["prediction"]) for x in halves)),
                flux_error=raw["flux_error"], conservation=raw["conservation"], steps=raw["steps"])


def score():
    pkts, hashes = parents("drift-spacing")
    rows = {}
    for params, files in pkts:
        q = files["spacing.json"]
        key = (q["ms"], int(q["sites"]), q["key"])
        if any(q[k] != v for k, v in params.items()) or key in rows:
            raise ValueError("wrong site parameters")
        rows[key] = q
    if set(rows) != set(itertools.product(TIMES, SITES, CASES)):
        raise ValueError("missing spacing trial")
    prior = json.loads(Path(__file__).with_name("fig4-fast.json").read_text())
    out = {}
    for ms in TIMES:
        earlier = prior["data"]["rows"][ms]
        if earlier["observation"] != two.point(ms):
            raise ValueError("changed figure inputs")
        ref = earlier["models"]["refined"]["prediction"]
        ladder = {}
        last_n, last_y = 40, earlier["models"]["fine"]["prediction"]
        for n in SITES:
            cur = {key: rows[ms, n, key] for key in CASES}
            y = {key: q["image"]["prediction"] for key, q in cur.items()}
            ladder[n] = dict(values=cur, time_change=y["half"]-y["base"],
                             uniform=y["offset"]-y["base"], space_change=y["half"]-last_y,
                             difference=y["half"]-ref,
                             second_order_estimate=extrapolate(last_y, y["half"], last_n, n))
            last_n, last_y = n, y["half"]
        out[ms] = dict(reference=ref, reference_margin=margin(ms, ref), ladder=ladder)
    return dict(rows=out, inputs=hashes, prior=prior["run"])


if __name__ == "__main__":
    mode, *args = sys.argv[1:]
    if mode == "score":
        from . import test_spacing
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_spacing)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise AssertionError("site spacing")
        evidence("summary", score())
    elif mode == "trial":
        ms, n, key = args
        evidence("spacing", probe(ms, int(n), key))
    else:
        raise ValueError(mode)
    verdict("diagnostic")
