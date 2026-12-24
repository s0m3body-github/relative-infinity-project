"""Two-cycle centre of mass at the nine periods of Nakajima et al., Fig. 4a."""
import itertools
import math
import sys
import unittest

import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import band, grid, returns

# PDF plot coordinates before the common SVG transform. x, lower cap, upper cap.
# https://arxiv.org/pdf/1507.02223#page=4 . Tick-centre calibration, not the dashed guide.
BARS = {
    "2.5": (839.179784, 1492.135261, 2073.372252),
    "5": (943.861389, 1628.119715, 2168.602023),
    "10": (1151.700111, 2131.099584, 2790.593697),
    "15": (1360.961689, 2189.030181, 2654.609243),
    "20": (1570.426532, 2649.832509, 3128.115650),
    "30": (1987.628464, 2696.888416, 3174.866658),
    "40": (2404.728763, 2579.604365, 3045.285059),
    "50": (2823.455184, 2626.457005, 3254.648270),
    "60": (3240.758749, 2779.617373, 3273.348673),
}
PLANS = {"drift-fig4": (tuple(BARS)[:2], 1), "drift-curve": (tuple(BARS)[2:], 4)}
WIDTH = 48
WAVES = ("wave", "refined")
LOCAL = {**returns.SETTINGS, "fine": (40, .22, 4, 0.), "fineoffset": (40, .22, 4, 10.)}
MODELS = WAVES + tuple(LOCAL)


def point(ms):
    x, lo, hi = BARS[ms]
    y0, y1 = 526.523676, 2976.479771
    return dict(x_ms=60*(x-734.498179)/(3240.758749-734.498179),
                mean=((hi+lo)/2-y0)/(y1-y0), sigma=(hi-lo)/(2*(y1-y0)))


def compare(cumulative, observation):
    if np.shape(cumulative) != (2,) or not np.isfinite(cumulative).all():
        raise ValueError("two finite cumulative displacements required")
    y = float(cumulative[1])/2
    delta = y-observation["mean"]
    return dict(first=float(cumulative[0]), second=float(cumulative[1]-cumulative[0]),
                prediction=y, residual=delta, z=delta/observation["sigma"])


def read(data, model):
    if model in WAVES:
        return data["position"].mean(0)
    return returns.observe(data)["image"]


def run(ms, model, sector):
    parts = next(parts for periods, parts in PLANS.values() if ms in periods)
    if not 0 <= sector < parts or model not in MODELS:
        raise ValueError("unknown sector or model")
    k = grid.nodes(parts*WIDTH)[sector::parts]
    period = float(ms)
    if model in WAVES:
        steps = 1024*math.ceil(period/5)
        L = 9
        if model == "refined":
            L, steps = 11, 2*steps
        raw = band.block("fast", period, 2, L, steps, k)
        raw.update(steps=steps, order=L)
    else:
        raw = returns.block("fast", period, 2, k, *LOCAL[model])
    return dict(ms=ms, model=model, sector=str(sector), cycles=2, k=k.tolist(),
                arrays={a: v.tolist() for a, v in raw.items() if isinstance(v, np.ndarray)},
                checks={a: v for a, v in raw.items() if not isinstance(v, np.ndarray)})


def combine(rows, model, observation):
    nk = WIDTH*len(rows)
    ks = np.array([q["k"] for q in rows]).T.ravel()
    np.testing.assert_allclose(ks, grid.nodes(nk), rtol=0., atol=1e-14)
    data = {}
    for key in rows[0]["arrays"]:
        a = np.stack([q["arrays"][key] for q in rows], axis=1)
        if a.shape != (WIDTH, len(rows), 2) or not np.isfinite(a).all():
            raise ValueError("incomplete two-cycle inputs")
        data[key] = a.reshape(nk, 2)
    result = compare(read(data, model), observation)
    halves = [read({k: v[i::2] for k, v in data.items()}, model)[1]/2 for i in range(2)]
    result.update(nk=nk, half_grid_change=float(max(abs(x-result["prediction"]) for x in halves)),
                  checks={k: max(q["checks"][k] for q in rows) for k in rows[0]["checks"]})
    if model in WAVES:
        result.update(excited=data["excited"].mean(0).tolist(),
                      dephase=compare(data["dephase"].mean(0), observation),
                      reset=compare(data["reset"].mean(0), observation))
    else:
        result.update(signed=compare(data["position"].mean(0), observation),
                      signal=data["signal"].mean(0).tolist())
    return result


def score(name):
    packets, hashes = parents(name)
    periods, count = PLANS[name]
    rows = {}
    for params, files in packets:
        row = files["two.json"]
        key = (row["ms"], row["model"], int(row["sector"]))
        if any(row[k] != v for k, v in params.items()) or key in rows or row["cycles"] != 2:
            raise ValueError("parameter mismatch")
        rows[key] = row
    if set(rows) != set(itertools.product(periods, MODELS, range(count))):
        raise ValueError("unexpected grid")
    result = {}
    for ms in periods:
        obs = point(ms)
        values = {m: combine([rows[ms, m, i] for i in range(count)], m, obs) for m in MODELS}
        y = {m: v["prediction"] for m, v in values.items()}
        result[ms] = dict(observation=obs, models=values,
                          wave_change=y["refined"]-y["wave"],
                          coarse_offset=y["offset"]-y["four"],
                          fine_offset=y["fineoffset"]-y["fine"],
                          fine_minus_reference=y["fine"]-y["refined"])
    return dict(rows=result, inputs=hashes)


if __name__ == "__main__":
    mode, *args = sys.argv[1:]
    if mode == "score":
        from . import test_two
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_two)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise AssertionError("Fig. 4a readout")
        evidence("summary", score(args[0]))
    elif mode == "trial":
        ms, model, sector = args
        evidence("two", run(ms, model, int(sector)))
    else:
        raise ValueError(mode)
    verdict("diagnostic")
