"""Reconstruct strict upper bounds directly from signed detector margins."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)
import argparse
from fractions import Fraction
from pathlib import Path
import numpy as np
from . import packet_screen as scan
from .data import save, sha
from .g_return import jsonable


def up(x):
    return np.nextafter(x, np.inf)


def round_up(n, d, limit, side):
    if side == "lower":
        return up(n + up(-limit * d))
    if side == "upper":
        return up(up(limit * d) - n)
    raise ValueError("Unknown side")


def margins(data, witness, free):
    """Round toward +infinity after each product and sum, including measured endpoints."""
    bound = np.zeros(len(data["34"][0]))
    scale = Fraction(0)
    for label, weight in witness:
        if weight <= 0:
            raise ValueError("All weights must be positive")
        key, side = label.split(":")
        source, *terms = key.split("/")
        y, third, *custom = data[source]
        i = int(terms[-1])
        if len(terms) == 2:
            row = scan.h.td.readings()[i]
            endpoint = 2 * Fraction(row[side]) - Fraction(row["observed"])
            if side == "lower":
                endpoint = -endpoint
            margin = third[:, i] if side == "lower" else -third[:, i]
            if free:
                scale += Fraction(weight) * endpoint
            else:
                margin = up(margin + up(float(endpoint)))
        else:
            e = source.split("-")[-1]
            control = e in ("16.5", "30", "50", "54", "100")
            row = (
                custom[0][i]
                if custom
                else (scan.p.ds.rows()[e][i] if control else scan.h.km.ROWS[i])
            )
            if not row["priority"] and not (e == "100" and i < 25):
                raise ValueError("Not enrolled")
            lim = (
                row[side]
                if i != 105
                else scan.h.adjudication.interval()[side == "upper"]
            )
            margin = round_up(y[:, i, 0], y[:, i, 1], lim, side)
        bound = up(bound + up(weight * margin))
    return bound, scale


def certify(data, witness, free, threshold=False, groups=None, omit=0):
    bound, scale = margins(data, witness, free)
    if groups is not None:
        if np.any(groups < 0):
            raise ValueError("Negative path probability")
        averaged = np.zeros(groups.shape[1])
        for w, upper in zip(groups, bound[: len(groups)], strict=True):
            averaged = up(averaged + up(w * upper))
        bound = np.r_[averaged, bound[len(groups) :]]
    bound = bound[omit:]
    if not np.all(bound < 0) or (free and scale > 0 and not threshold):
        raise ArithmeticError("Unverified exclusion")
    return dict(
        maximum=float(bound.max()),
        closest=int(bound.argmax()),
        constraints=len(witness),
        scale_exact=str(scale),
        coefficient=float(scale),
    )


def combined(root):
    folders = [root / "nominal", root / "coupled/nominal"]
    p, data = scan.read_panel(folders[0])
    q, more = scan.read_panel(folders[1], False)
    for n in data:
        data[n] = tuple(
            np.concatenate([a, b]) for a, b in zip(data[n], more[n], strict=True)
        )
    labels, a, b = scan.build(data)
    scores = scan.score_priors(labels, a, b)
    info = dict(
        counts=[159, len(p), len(q)],
        reports=[sha(f / "manifest.json") for f in folders],
        passed=[
            int(np.count_nonzero(v > 0)) for v in np.split(scores, [159, 159 + len(p)])
        ],
        tests={},
    )
    print(info["counts"], info["passed"], flush=True)
    for kind in ("nominal", "all", "drop-integral", "parents", "34", "36"):
        keep = np.array(
            [
                {
                    "nominal": True,
                    "all": True,
                    "parents": "-" not in name.split("/")[0],
                    "drop-integral": "/105:" not in name,
                    "34": name.startswith("34/"),
                    "36": name.startswith("36/"),
                }[kind]
                for name in labels
            ]
        )
        free = kind != "nominal"
        mat = np.column_stack((a[keep], b[keep])) if free else a[keep] + b[keep, None]
        res = scan.game(np.array(labels)[keep], mat)
        if res["upper"] < 0:
            res["certificate"] = certify(data, res["dual"], free)
        info["tests"][kind] = res
        print(kind, res["lower"], res["upper"], len(res["dual"]), flush=True)
        save(root / "certificate.json", jsonable(info))
    return info


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=scan.ROOT)
    combined(**vars(parser.parse_args()))
