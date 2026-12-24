"""Outer bounds on possible fits after shifting the 25 independent training inputs."""

import argparse
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from ... import generate, readout
from ..material_channels import calibration, certificate
from . import intervals, reduce


def run(work, cells):
    cfg, direct, data = reduce.load(34, 40, 100.0, work)
    blocks, _ = reduce.outgoing(data, direct, "raw", 0)
    low = reduce.low_columns(data, direct, cfg, blocks)
    obs = list(calibration.targets())
    evaluate, lip = calibration.coulomb_curves(data, low, obs, calibrate=False)
    edges = np.linspace(-1.0, 1.0, cells + 1)
    centres = (edges[1:] + edges[:-1]) / 2
    values = np.array([evaluate(g) for g in centres])
    roots = np.sqrt(np.maximum(0, values))
    amp_margin = np.array(lip) / cells + 1e-10
    lower = np.maximum(0, roots - amp_margin) ** 2
    upper = (roots + amp_margin) ** 2
    centres_obs = np.array([r["observed"] for r in obs])
    below = centres_obs - np.array([r["lower"] for r in obs])
    above = np.array([r["upper"] for r in obs]) - centres_obs
    fit = readout.archive(reduce.DATA / "fit34-r40.json")["coulomb"]["joint"]
    candidates = [evaluate(g) for g in list(np.linspace(-1, 1, 65)) + [fit]]
    boxes = {}
    for name, prefix in (("one_bar", ""), ("two_pixels", "pixel_")):
        xmin, xmax = (
            np.array([r[prefix + k] for r in obs]) for k in ("lower", "upper")
        )
        allowed = np.ones(cells, dtype=bool)
        for anchor in candidates:
            difference = intervals.minimum_loss_change(
                lower,
                upper,
                anchor,
                xmin,
                xmax,
                below,
                above,
                minimum=np.minimum,
                maximum=np.maximum,
            )
            allowed &= np.sum(difference, axis=1) <= 1e-8
        outer = certificate.runs(allowed, edges)

        def shifted_fit(x):
            residual = values - x
            scores = np.sum(
                (residual / np.where(residual < 0, below, above)) ** 2, axis=1
            )
            i = int(np.argmin(scores))

            def objective(g):
                d = evaluate(g) - x
                return float(np.sum((d / np.where(d < 0, below, above)) ** 2))

            lo, hi = edges[max(0, i - 1)], edges[min(cells, i + 2)]
            refined = minimize_scalar(objective, bounds=(lo, hi), method="bounded")
            g, score = min(
                [
                    (float(refined.x), float(refined.fun)),
                    (-1.0, objective(-1.0)),
                    (1.0, objective(1.0)),
                ],
                key=lambda t: t[1],
            )
            return dict(strength=g, objective=score)

        trials = [shifted_fit(x) for x in (xmin, centres_obs, xmax)]
        if not all(any(a <= t["strength"] <= b for a, b in outer) for t in trials):
            raise ArithmeticError(
                "A valid shifted training fit fell outside its enclosure"
            )
        boxes[name] = dict(outer_strengths=outer, coherent_lower_central_upper=trials)
    return dict(
        cells=cells,
        nominal=fit,
        comparison_strengths=len(candidates),
        fixed_widths=True,
        objective_roundoff_pad=1e-8,
        weighted_amplitude_roundoff_pad=1e-10,
        inputs=25,
        boxes=boxes,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=int, default=8192)
    p.add_argument("--work", type=Path, default=reduce.WORK)
    p.add_argument("--out", type=Path, default=reduce.DATA / "training-envelope.json")
    a = p.parse_args()
    generate.save_json(a.out, run(a.work, a.cells))
