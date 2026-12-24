"""Minimum shared third-shell calibration with checked column pricing."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
from fractions import Fraction
import numpy as np
from . import packet_certificate as cert, packet_screen as scan
from .data import save, sha
from .g_return import jsonable


def threshold(labels, a, b, seed):
    scale = np.maximum(abs(b), np.max(abs(a), axis=1))
    mat = a / scale[:, None]
    rhs = b / scale
    ids = np.unique(seed)
    for it in range(120):
        n = len(ids)
        r = scan.h.linprog(
            np.r_[np.zeros(n), 1.0],
            A_ub=-np.c_[mat[:, ids], rhs],
            b_ub=np.zeros(len(b)),
            A_eq=[np.r_[np.ones(n), 0.0]],
            b_eq=[1.0],
            method="highs",
            options={
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        if not r.success:
            raise ArithmeticError(r.message)
        w = r.x[:-1]
        q = -r.ineqlin.marginals / scale
        price = q @ a
        if price.max() + r.fun < 1e-8:
            break
        ids = np.union1d(ids, np.argsort(price)[-16:])
    else:
        raise ArithmeticError("Pricing did not converge")
    margin = a[:, ids] @ w + b * r.fun
    if (
        abs(w.sum() - 1) > 1.0e-9
        or (margin / scale).min() < -1.0e-8
        or w.min() < -1e-11
    ):
        raise ArithmeticError("Infeasible trial")
    return dict(
        estimate=r.fun,
        iterations=it + 1,
        trial=[(i, x) for i, x in zip(ids, w) if x > 0],
        dual=[(k, v) for k, v in zip(labels, q) if v > 0],
        tight=[label for label, v in zip(labels, margin / scale) if abs(v) < 1e-7],
    )


def library(root):
    folders = [root / "nominal", root / "coupled/nominal"]
    p, data = scan.read_panel(folders[0])
    q, more = scan.read_panel(folders[1], False)
    for name in data:
        data[name] = tuple(
            np.concatenate([a, b]) for a, b in zip(data[name], more[name], strict=True)
        )
    return data


def fit(root):
    data = library(root)
    labels, a, b = scan.build(data)
    original = json.loads((root / "certificate.json").read_bytes())
    trial = original["tests"]["all"]["trial"]
    seed = [i for i, w in trial if i < a.shape[1]]
    report = dict(certificate=sha(root / "certificate.json"), tests={})
    for key in ("all", "parents", "34", "36", "drop-integral"):
        mask = np.array(
            [
                {
                    "all": True,
                    "parents": "-" not in label.split("/")[0],
                    "34": label.startswith("34/"),
                    "36": label.startswith("36/"),
                    "drop-integral": "/105:" not in label,
                }[key]
                for label in labels
            ]
        )
        res = threshold(np.array(labels)[mask], a[mask], b[mask], seed)
        c = cert.certify(data, res["dual"], True, threshold=True)
        s = Fraction(c["scale_exact"])
        if s <= 0:
            raise ArithmeticError("Unexpected scale sign")
        res["certified_minimum"] = np.nextafter(
            float(-Fraction(c["maximum"]) / s), -np.inf
        )
        res["proof"] = c
        w = np.zeros(a.shape[1])
        for i, v in res["trial"]:
            w[i] = v
        print(
            key,
            res["estimate"],
            res["certified_minimum"],
            len(res["trial"]),
            len(res["dual"]),
            [k for k in res["tight"] if "/n3/" in k],
            flush=True,
        )
        report["tests"][key] = res
        save(root / "threshold.json", jsonable(report))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=scan.ROOT)
    fit(**vars(parser.parse_args()))
