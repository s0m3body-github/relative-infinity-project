"""Fit material phase returns in one apparatus and bound their transfer to another."""

import sys
import numpy as np
from scipy.optimize import linprog
from .parallel_reductions import parents
from .science import evidence, verdict

FAMILIES = ("delays", "relaxations", "oscillators", "all")
FOLDS = ("stanford", "florence", "wide", "two-cloud")


def transfer(pulls, err, train, held):
    n = pulls.shape[1]
    one = np.ones(n)

    def signed(ids):
        return np.vstack(((pulls - err)[ids], (-pulls - err)[ids]))

    def fit(ids):
        a = signed(ids)
        r = linprog(
            np.r_[np.zeros(n), 1.0],
            A_ub=np.c_[a, -np.ones(len(a))],
            b_ub=np.zeros(len(a)),
            A_eq=[np.r_[one, 0]],
            b_eq=[1.0],
            method="highs",
        )
        if not r.success:
            raise ArithmeticError(r.message)
        return r.x

    x = fit(train)
    w = x[:-1]
    result = dict(
        train_feasible=bool(x[-1] <= 2 + 1e-8),
        training_minimax=float(x[-1]),
        training_weights=w.tolist(),
        held_pulls=(pulls[held] @ w).tolist(),
        joint_minimax=float(fit([*train, *held])[-1]),
        rows=[],
    )
    if not result["train_feasible"]:
        return result
    a = signed(train)

    def extreme(c):
        r = linprog(
            c,
            A_ub=a,
            b_ub=np.full(len(a), 2.0 + 1e-8),
            A_eq=[one],
            b_eq=[1.0],
            method="highs",
        )
        if not r.success:
            raise ArithmeticError(r.message)
        return float(r.fun)

    for i in held:
        lo, hi = extreme(pulls[i] - err[i]), -extreme(-pulls[i] - err[i])
        state = (
            "excluded"
            if lo > 2 + 1e-7 or hi < -2 - 1e-7
            else "inside"
            if lo >= -2 - 1e-7 and hi <= 2 + 1e-7
            else "ambiguous"
        )
        result["rows"].append(dict(row=i, range=[lo, hi], classification=state))
    return result


def study(coarse, fine, family, fold):
    for k in (
        "modes",
        "rows",
        "placement",
        "scored",
        "observed",
        "errors",
        "published_pulls",
    ):
        if coarse[k] != fine[k]:
            raise ValueError("Unmatched interferometer calibration")
    modes = [
        i
        for i, (name, _, _) in enumerate(fine["modes"])
        if name == "prompt"
        or family == "all"
        or name
        == {"delays": "delay", "relaxations": "relax", "oscillators": "osc"}.get(family)
    ]
    obs = np.array(fine["observed"])
    se = np.array(fine["errors"])
    last = len(obs) - 2
    keep = fine["scored"]
    choices = {
        "stanford": [i for i in keep if i < last],
        "florence": [last, last + 1],
        "wide": [i for i in keep if i < last and fine["rows"][i][1] == "wide"],
        "two-cloud": [last],
    }
    train = choices[fold]
    held = [i for i in keep if i not in train]
    if not held or not train:
        raise ValueError("Empty calibration or test")
    y = np.array(fine["vertex_predictions"])[:, modes]
    dy = abs(y - np.array(coarse["vertex_predictions"])[:, modes])
    dy[-1] += np.array(fine["curvature_error_per_mode_rad"])[modes]
    pulls = (y - obs[:, None]) / se[:, None]
    return dict(
        training=train,
        held=held,
        modes=[fine["modes"][i] for i in modes],
        rows=fine["rows"],
        observed=obs.tolist(),
        errors=se.tolist(),
        published_pulls=fine["published_pulls"],
        nominal=transfer(pulls, np.zeros_like(y), train, held),
        widened=transfer(pulls, dy / se[:, None], train, held),
    )


if __name__ == "__main__":
    place, family, fold = sys.argv[1:]
    packets, hashes = parents("clock-kernel-bank")
    runs = {
        p["resolution"]: f["common-kernel.json"]
        for p, f in packets
        if p["placement"] == place
    }
    if set(runs) != set(("coarse", "fine")) or len(packets) != 2:
        raise ValueError("Incomplete mesh pair")
    evidence(
        "clock-crosslab",
        dict(
            placement=place,
            family=family,
            fold=fold,
            inputs=hashes,
            **study(runs["coarse"], runs["fine"], family, fold),
        ),
    )
    verdict("diagnostic")
