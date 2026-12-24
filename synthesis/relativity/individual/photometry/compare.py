"""Test each pair of geometries against the very same held photometry."""

import sys
import unittest
from unittest.mock import patch

import numpy as np
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .common import DATA, model, paired
from . import fits

CONTRASTS = {"speed": ("low", "high"), "transfer": ("from5", "from7")}


def direction(score):
    values = np.array(
        [score["total"], *score["delete_night"].values(), *score["quantiles"]]
    )
    return 1 if np.all(values > 0) else -1 if np.all(values < 0) else 0


def matched_data(g, base, row, setting, fold, radius):
    data, held = fits.instrument(g, base, setting, fold, radius)
    data.sd = data.initial_sd * np.asarray(row["levels"])[data.block]
    if row["held"] != base.names[held].tolist() or row["train"] != int(data.use.sum()):
        raise ValueError("unmatched orbit")
    for x, k in ((data.y, "y"), (data.sd, "sigma")):
        np.testing.assert_allclose(x[held], row[k], rtol=1.0e-12, atol=1.0e-14)
    return data, held


def profile(base, obs, preds, use):
    # All costs below use the same exposures, normalization and error weights.
    y, sigma = obs[use].T
    cycle, night = base.cycle[use], base.night[use]
    band = base.filter[use]
    res = {key: y - p[use] for key, p in preds.items()}
    square = {key: (v / sigma) ** 2 for key, v in res.items()}
    stats = {
        key: dict(
            chi2=float(square[key].sum()),
            mean=float(v.mean()),
            rms=float(np.mean(v**2) ** 0.5),
        )
        for key, v in res.items()
    }
    scores = {}
    for name, (a, b) in CONTRASTS.items():
        delta = square[b] - square[a]
        d = paired(delta, cycle, night)
        # Diagonal noise is an instrument diagnostic, not a significance model.
        distance = float(np.linalg.norm((res[a] - res[b]) / sigma))
        scores[name] = dict(
            **d,
            direction=direction(d),
            separation=distance,
            by_filter={f: float(delta[band == f].sum()) for f in ("g", "r")},
            by_fold=[float(delta[cycle % 4 == j].sum()) for j in range(4)],
        )
    return dict(count=int(use.sum()), fits=stats, scores=scores)


def compare(g, base, packets, setting, radius):
    use = np.zeros(len(base.names), bool)
    obs = np.full((len(use), 2), np.nan)
    keys = ("low", "high", "from5", "from7")
    preds = {
        shape: {k: np.full(len(use), np.nan) for k in keys} for shape in fits.SHAPES
    }
    free = {shape: [] for shape in fits.SHAPES}
    for fold in fits.GRID["fold"]:
        row = packets[setting, fold, radius]["row"]
        data, held = matched_data(g, base, row, setting, fold, radius)
        if (held & use).any():
            raise ValueError("overlapping folds")
        use |= held
        obs[held, 0] = row["y"]
        obs[held, 1] = row["sigma"]
        for shape in fits.SHAPES:
            params = fits.variant(setting, shape)
            local = row["shapes"][shape]
            for label, speed in fits.SPEEDS.items():
                if local[label]["k2"] != speed:
                    raise ValueError("fixed speed changed")
                preds[shape][label][held] = local[label]["prediction"]
            fit = local["free"]
            free[shape].append(
                dict(
                    k2=fit["k2"],
                    bound=fit["at_bound"][-1],
                    restart=fit["restart"],
                    inclination=fit["theta"][2],
                )
            )
            for source in fits.GRID["radius"]:
                other = packets[setting, fold, source]["row"]
                if other["held"] != row["held"]:
                    raise ValueError("aperture split")
                solution = other["shapes"][shape]["free"]
                prediction = fits.predict(data, held, solution, params)
                if source == radius:
                    np.testing.assert_allclose(
                        prediction, fit["prediction"], rtol=0.0, atol=1e-8
                    )
                preds[shape]["from" + str(source)][held] = prediction
    if not np.array_equal(
        use, np.ones_like(use) if setting == "inclusive" else base.use
    ):
        raise ValueError("incomplete sample")
    return {
        shape: dict(
            free_by_fold=free[shape],
            original_split=profile(base, obs, p, use & (base.cycle % 4 == 0)),
            pooled=profile(base, obs, p, use),
        )
        for shape, p in preds.items()
    }


def evaluate(g):
    packets, ids = collect(
        "gemini-fit", fits.GRID, lambda r: r["sources"] == fits.INPUTS
    )
    base = g.Photometry(DATA)
    groups = {}
    for setting in fits.GRID["setting"]:
        for radius in fits.GRID["radius"]:
            for name, result in compare(g, base, packets, setting, radius).items():
                groups[f"{setting}/{radius}/{name}"] = result
    decision = {}
    for key in CONTRASTS:
        directions = {r["pooled"]["scores"][key]["direction"] for r in groups.values()}
        decision[key] = (
            "first"
            if directions == {1}
            else "second" if directions == {-1} else "unresolved"
        )
    return dict(
        inputs=ids,
        sources=fits.INPUTS,
        groups=groups,
        decision=decision,
        candidates=CONTRASTS,
        speeds_km_s=fits.SPEEDS,
        nights=base.nights.tolist(),
    )


if __name__ == "__main__":
    g = model()
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__ + ".test_optical")
    if not unittest.TextTestRunner().run(suite).wasSuccessful():
        sys.exit(1)
    with patch.object(g.orbit, "forecast", side_effect=AssertionError("decay leakage")):
        summary = evaluate(g)
    evidence("summary", summary)
    verdict("diagnostic")
