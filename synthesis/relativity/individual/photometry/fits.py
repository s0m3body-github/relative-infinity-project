"""Fit one Gemini training sample. This code never looks up an orbital decay."""

import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from .common import DATA, RESULTS, SOURCES, model, partition

GRID = dict(
    setting=["nominal", "sequence", "inclusive", "ensemble", "fine"],
    fold=list(range(4)),
    radius=[5, 7],
)
SPEEDS = {"low": 310.95419401683466, "high": 328.1383588033668}
INPUTS = {**SOURCES, "fits": sha(Path(__file__))}
SHAPES = ("roche", "free_modulation")


def variant(setting, shape="roche"):
    params = dict(steps=1024, grid="default") if setting == "fine" else {}
    if shape == "free_modulation":
        params["extra"] = True
    return params


def instrument(g, base, setting, fold, radius):
    data = g.Photometry(
        DATA,
        aperture=radius,
        ensemble=setting == "ensemble",
        use_sequence=setting == "sequence",
        quality=setting != "inclusive",
    )
    train, held = partition(base, fold, setting == "inclusive")
    if not (
        np.array_equal(data.names, base.names)
        and np.array_equal(data.use, train | held)
        and data.rv_centre == 616.9
        and data.rv_sd == 5.0
    ):
        raise ValueError("unmatched exposures or primary velocity prior")
    data.use = train
    for j in np.unique(base.block):
        group = data.block == j
        scale = np.median(data.y[group & train])
        data.y[group] /= scale
        data.initial_sd[group] /= scale
    data.sd = data.initial_sd.copy()
    return data, held


def predict(data, held, fit, params):
    th = np.asarray(fit["theta"])
    _, coef = data.evaluate(th, fit["k2"], params)
    return (data.design_matrix(th, fit["k2"], params) @ coef)[held]


def run(g, setting, fold, radius):
    base = g.Photometry(DATA)
    for k, file in zip(SPEEDS, ("roche", "wide")):
        if (
            json.loads((RESULTS / (file + "-geometry.json")).read_bytes())["best"]["k2"]
            != SPEEDS[k]
        ):
            raise ValueError("original geometry changed")
    data, held = instrument(g, base, setting, fold, radius)
    levels = data.calibrate_noise(variant(setting))
    samples = {}
    for shape in SHAPES:
        params = variant(setting, shape)
        fits = {}
        for label, speed in [*SPEEDS.items(), ("free", None)]:
            # Always try the historical starting point first. A local optimizer
            # limit is reported even when an optical-only restart succeeds.
            try:
                fit = g.fit(data, speed, params)
                restart = None
            except RuntimeError as err:
                if label != "free":
                    raise
                initial = min(fits.values(), key=lambda z: z["chi2"])
                restart = dict(reason=str(err), k2=initial["k2"])
                fit = g.fit(
                    data, None, params, start=[*initial["theta"], initial["k2"]]
                )
            prediction = predict(data, held, fit, params)
            fits[label] = dict(
                **fit,
                restart=restart,
                prediction=prediction.tolist(),
                held_square=float(
                    np.sum(((data.y[held] - prediction) / data.sd[held]) ** 2)
                )
            )
        samples[shape] = fits
    return dict(
        train=int(data.use.sum()),
        held=base.names[held].tolist(),
        y=data.y[held].tolist(),
        sigma=data.sd[held].tolist(),
        levels=levels,
        shapes=samples,
    )


if __name__ == "__main__":
    g = model()
    par = dict(setting=sys.argv[1], fold=int(sys.argv[2]), radius=int(sys.argv[3]))
    with patch.object(g.orbit, "forecast", side_effect=AssertionError("decay leakage")):
        result = run(g, **par)
    evidence("reading", dict(parameters=par, sources=INPUTS, row=result))
    verdict("diagnostic")
