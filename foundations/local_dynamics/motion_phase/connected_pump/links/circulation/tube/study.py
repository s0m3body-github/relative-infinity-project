"""One preparation, two physical laws and the same camera at every measured speed."""
import itertools
import math
import sys
import unittest

import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from .. import two
from . import evolve, camera

NOMINAL = ("nominal", "small", "half", "large", "wide", "weak", "stiff", "release")
POWERS = ("27x30", "33x30", "30x27", "30x33", "27x27", "33x33", "27x33", "33x27")
SOLVERS = ("local", "wave")
TIMES = tuple(two.BARS)
PAIRS = tuple(itertools.product(NOMINAL+POWERS, SOLVERS)) + (("offset", "local"),)
MIXES = {"short": ("27x30", "33x30"), "long": ("30x27", "30x33"),
         "both": ("27x27", "33x33"), "opposed": ("27x33", "33x27")}


def config(label):
    if label not in NOMINAL+POWERS+("offset",):
        raise ValueError(label)
    n = {"small": 20, "large": 48}.get(label, 32)
    return dict(n=n, radius=32 if label == "wide" else 24,
                depths=list(map(int, label.split("x"))) if label in POWERS else [30, 30],
                ratio={"weak": .14, "stiff": .50}.get(label, .15),
                limit=.22 if label == "half" else .44,
                per_ms={"small": 512, "half": 2048, "large": 2048}.get(label, 1024),
                offset=10. if label == "offset" else 0., release=label == "release",
                keep=64, temperature=1.2)


def compare(ms, obs):
    target = two.point(ms)
    delta = obs["camera"]-target["mean"]
    return dict(**obs, residual=delta, z=delta/target["sigma"],
                camera_effect=obs["camera"]-obs["moment"],
                width_within_one=bool(abs(obs["width_px"]-3.7) <= .5))


def combine(frames, weights):
    if (not frames or len(frames) != len(weights) or min(weights) < 0
            or not math.isclose(sum(weights), 1.) or
            any(q["pixels"] != frames[0]["pixels"] for q in frames)):
        raise ValueError("unmatched profiles")
    combined = {k: sum(w*np.asarray(f[k]) for w, f in zip(weights, frames))
                for k in ("mass", "first", "counts")}
    return camera.fit(dict(combined, pixels=frames[0]["pixels"]))


def run(ms, label, solver):
    if ms not in TIMES or (label, solver) not in PAIRS:
        raise ValueError("unknown drive")
    cfg = config(label)
    n, keep = cfg["n"], cfg["keep"]
    x, trap, short, long = evolve.mesh(n, cfg["radius"], cfg["ratio"], cfg["depths"])
    E, U, w = evolve.initial(trap+short+long, n, keep, cfg["temperature"])
    static = short if cfg["release"] else short+trap
    args = (x, static, cfg["depths"][1], E[:keep], U, n, float(ms))
    if solver == "wave":
        image, action, error = evolve.wave(*args, cfg["per_ms"])
    else:
        image, action, error = evolve.local(*args, cfg["limit"], cfg["offset"])
    if error > 2.e-7 or not np.isfinite(image).all() or not np.isfinite(action).all():
        raise ArithmeticError("lost normalization")
    profiles = {}
    asymmetry = 0.
    weights = {"10": w[0, :keep], "20": w[1, :keep], "equal": (w[0, :keep]+w[1, :keep])/2}
    for key, v in weights.items():
        cloud = image@v
        current = action@v
        signed = current@x/current.sum(1)
        asymmetry = max(asymmetry, float(np.sum(abs(cloud[0]-cloud[0, ::-1]))/cloud[0].sum()))
        edge = cloud[:, abs(x) > cfg["radius"]-2].sum(1)/cloud.sum(1)
        frame = camera.project(x, cloud, 3., 0.)
        extra = {name: camera.observe(x, cloud, 3., phase, as_sigma=broad)["camera"]
                 for name, phase, broad in (("left", -.35, False), ("right", .35, False),
                                             ("broad", 0., True))}
        profiles[key] = dict(frame=frame, comparison=compare(ms, camera.fit(frame)),
                             alternatives=extra, signed=float((signed[-1]-signed[0])/2),
                             edge=edge.tolist())
    return dict(ms=ms, setting=label+"-"+solver, config=cfg, solver=solver,
                compiled=evolve.njit is not None, error=error, initial_asymmetry=asymmetry,
                tail={str(N): float(w[i, keep:].sum()/N) for i, N in enumerate(evolve.NUMBERS)},
                profiles=profiles)


def compact(q):
    obs = q["comparison"]
    return dict(y=obs["camera"], z=obs["z"], width=obs["width_px"],
                camera=obs["camera_effect"], signed=q["signed"], edge=max(q["edge"]),
                pixel=max(abs(q["alternatives"][j]-obs["camera"]) for j in ("left", "right")),
                blur=q["alternatives"]["broad"]-obs["camera"])


def synthesize(data):
    cases = {}
    for key in ("10", "20", "equal"):
        result = {}
        for ms in TIMES:
            cells = {(label, s): data[ms, label, s]["profiles"][key] for label, s in PAIRS}
            nominal = {s: compact(cells["nominal", s]) for s in SOLVERS}
            shifts = {s: {k: cells[k, s]["comparison"]["camera"]-nominal[s]["y"]
                          for k, other in PAIRS if other == s and k != "nominal"}
                      for s in SOLVERS}
            mixture = {}
            for name, (a, b) in MIXES.items():
                mixture[name] = {}
                for s in SOLVERS:
                    frames = [cells[j, s]["frame"] for j in (a, "nominal", b)]
                    q = compare(ms, combine(frames, [.25, .5, .25]))
                    mixture[name][s] = dict(y=q["camera"], z=q["z"], width=q["width_px"])
            result[ms] = dict(observation=two.point(ms), nominal=nominal, changes=shifts,
                              mixtures=mixture,
                              paired={k: cells[k, "local"]["comparison"]["camera"]
                                      -cells[k, "wave"]["comparison"]["camera"]
                                      for k in NOMINAL+POWERS})
        cases[key] = result
    return cases


def score():
    pkts, hashes = parents("drift-tube")
    data = {}
    for params, files in pkts:
        q = files["tube.json"]
        label, s = params["setting"].split("-")
        key = (params["ms"], label, s)
        if (key in data or q["config"] != config(label) or q["solver"] != s
                or any(q[k] != v for k, v in params.items())):
            raise ValueError("duplicate or mislabelled cloud")
        data[key] = q
    if set(data) != {(ms, k, s) for ms in TIMES for k, s in PAIRS}:
        raise ValueError("incomplete curve")
    return dict(rows=synthesize(data), inputs=hashes,
                max_error=max(q["error"] for q in data.values()),
                max_tail=max(max(q["tail"].values()) for q in data.values()),
                max_initial_asymmetry=max(q["initial_asymmetry"] for q in data.values()))


def checks():
    from . import test_protocol, test_tube
    suite = unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromModule(m)
                               for m in (test_tube, test_protocol))
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        raise AssertionError("cloud preparation and imaging")


if __name__ == "__main__":
    mode, *args = sys.argv[1:]
    if mode == "trial":
        ms, setting = args
        evidence("tube", run(ms, *setting.split("-")))
    elif mode == "score":
        checks()
        evidence("summary", score())
    elif mode == "check":
        checks()
        evidence("checks", dict(compiled=evolve.njit is not None))
    else:
        raise ValueError(mode)
    verdict("diagnostic")
