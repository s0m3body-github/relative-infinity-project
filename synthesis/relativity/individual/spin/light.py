"""Test timing-selected equal-velocity pairs against their actual optical likelihood."""

import sys
from pathlib import Path
from unittest.mock import patch
import numpy as np
from scipy.optimize import least_squares
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from ..photometry import fits
from ..photometry.common import DATA, model
from . import gap

GRID = dict(setting=fits.GRID["setting"], radius=fits.GRID["radius"])
SOURCES = dict(gap=gap.SOURCE, optics=fits.INPUTS, light=sha(Path(__file__)))


def constrained(g, data, params, best, item):
    m1, m2, a, h, i = item["state"]
    k1, k2 = item["k1"], item["k2"]
    axis = gap.r.b.geometry(k1, k2, 1.0, 1.0, i)[2]
    fixed = np.array([a / axis, h / axis, i])
    np.testing.assert_allclose(
        gap.r.b.geometry(k1, k2, *fixed), item["state"], rtol=1.0e-11
    )

    def residual(x):
        return data.evaluate(np.r_[fixed, x, k1], k2, params)[0]

    trial = []
    for start in (g.START[3:9], np.array(best["theta"][3:9])):
        fit = least_squares(
            residual,
            start,
            bounds=(g.LO[3:9], g.HI[3:9]),
            x_scale=g.SCALE[3:9],
            ftol=1.0e-10,
            xtol=1.0e-9,
            max_nfev=300,
        )
        if not fit.success:
            raise ArithmeticError(fit.message)
        cost = float(fit.fun @ fit.fun + ((k1 - data.rv_centre) / data.rv_sd) ** 2)
        trial.append(
            dict(
                cost=cost,
                delta=cost - best["chi2"],
                nuisance=fit.x.tolist(),
                signed_mean_sigma=float(fit.fun.mean()),
                bound=fit.active_mask.tolist(),
            )
        )
    return dict(
        fixed=fixed.tolist(),
        k1=k1,
        k2=k2,
        best=min(trial, key=lambda x: x["cost"]),
        both_starts=trial,
    )


def challenge(g, setting, radius, pair):
    data = g.Photometry(
        DATA,
        aperture=radius,
        ensemble=setting == "ensemble",
        use_sequence=setting == "sequence",
        quality=setting != "inclusive",
    )
    scales = data.calibrate_noise(fits.variant(setting))
    out = {}
    for shape in fits.SHAPES:
        params = fits.variant(setting, shape)
        best = g.fit(data, None, params)
        out[shape] = dict(
            free=best,
            examples=[constrained(g, data, params, best, item) for item in pair],
        )
    return dict(n=int(data.use.sum()), scales=scales, shapes=out)


def test_pair(par):
    pk, ids = parents("j0651-spin-bound")
    if len(pk) != 1 or pk[0][1]["summary.json"]["sources"] != gap.SOURCE:
        raise ValueError("unexpected trial evidence")
    win = pk[0][1]["summary.json"]["winner"]
    result = None
    if win:
        g = model()
        with patch.object(
            g.orbit, "forecast", side_effect=AssertionError("decay in optical score")
        ):
            result = challenge(g, par["setting"], par["radius"], win["pair"])
    return dict(inputs=ids, row=result, sources=SOURCES, parameters=par)


def join():
    packets, ids = collect("j0651-spin-light", GRID, lambda q: q["sources"] == SOURCES)
    first = next(iter(packets.values()))["inputs"]
    contrasts = {}
    for (setting, radius), entry in packets.items():
        if entry["inputs"] != first:
            raise ValueError("different stellar pair")
        if entry["row"] is not None:
            for shape, y in entry["row"]["shapes"].items():
                contrasts[f"{setting}/{radius}/{shape}"] = dict(
                    free=y["free"]["chi2"],
                    k2=y["free"]["k2"],
                    delta=[p["best"]["delta"] for p in y["examples"]],
                    spread=[
                        abs(p["both_starts"][0]["cost"] - p["both_starts"][1]["cost"])
                        for p in y["examples"]
                    ],
                )
    return dict(inputs=ids, bound=first, sources=SOURCES, contrasts=contrasts)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        evidence(
            "reading", test_pair(dict(setting=sys.argv[1], radius=int(sys.argv[2])))
        )
    else:
        evidence("summary", join())
    verdict("diagnostic")
