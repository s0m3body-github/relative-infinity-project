"""Minimum normalization after preserving offset weights and external calibration controls."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
import numpy as np
from . import packet_threshold as pt, packet_screen as scan, packet_controls as controls
from . import packet_joint as joint, packet_certificate as cert
from .data import save, sha
from .g_return import jsonable


def solve(labels, a, b, data, groups=None, omit=0):
    if groups is not None:
        a = np.column_stack((a[:, : len(groups)] @ groups, a[:, len(groups) :]))
    a = a[:, omit:]
    result = scan.game(labels, np.column_stack((a, b)))
    if result["upper"] < 0:
        result["proof"] = cert.certify(
            data, result["dual"], True, groups=groups, omit=omit
        )
    else:
        seed = [i for i, w in result["trial"] if i < a.shape[1]]
        opt = pt.threshold(labels, a, b, seed)
        c = cert.certify(
            data, opt["dual"], True, threshold=True, groups=groups, omit=omit
        )
        if Fraction(c["scale_exact"]) <= 0:
            raise ArithmeticError("Invalid scale coefficient")
        opt["proof"] = c
        opt["certified_minimum"] = np.nextafter(
            float(-Fraction(c["maximum"]) / Fraction(c["scale_exact"])), -np.inf
        )
        result["minimum"] = opt
    return result


def study(root):
    data = pt.library(root)
    labels, a, b = scan.build(data)
    old, g = joint.original()
    result = dict(source=sha(root / "controls/manifest.json"), tests={})

    def add(name, l, x, y, groups=None, omit=0):
        r = solve(l, x, y, data, groups, omit)
        result["tests"][name] = r
        print(
            name,
            len(l) // 2,
            r["upper"],
            r.get("minimum", {}).get("estimate"),
            len(r["dual"]),
            flush=True,
        )
        save(root / "limits.json", jsonable(result))

    add("packets", labels, a, b, omit=len(old))
    add("grouped", labels, a, b, g)
    extra = list(controls.extra(root))
    for target in ("100", "50", "54", "16.5", "30"):
        for name in controls.KEYS:
            if name.split("-")[1] == target:
                data[name] = (
                    np.load(root / "controls" / (name + ".npy"), mmap_mode="r"),
                    None,
                )
        rows = [
            (k, u, v) for k, u, v in extra if k.split("/")[0].endswith("-" + target)
        ]
        labels += [k + side for k, _, _ in rows for side in (":lower", ":upper")]
        a = np.concatenate((a, np.array([col for k, u, v in rows for col in (u, v)])))
        b = np.r_[b, np.zeros(2 * len(rows))]
        add(target, labels, a, b)
        if target == "100":
            add("grouped-100", labels, a, b, g)
    mask = np.array(["/105:" not in k for k in labels])
    add("drop-integral", np.array(labels)[mask], a[mask], b[mask])


if __name__ == "__main__":
    study(scan.ROOT)
