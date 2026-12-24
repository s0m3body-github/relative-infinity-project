"""Frozen examples with only the specified 100 eV recalibration, no new weights."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import finite_joint as fj
from .data import save, sha
from .g_return import jsonable

tj = fj.tj
ft = fj.ft
ROOT = fj.ROOT
st = ft.st


def fixed(cat, ranges):
    t = json.loads((tj.ROOT / "confirm.json").read_bytes())["tests"]
    active = {}
    for kind, width in ft.OPTIONS:
        folder = ft.folder(kind, width).name
        start, stop = ranges[folder]
        indices = {cat[i][1][1:3]: i for i in range(start, stop)}
        (zero,) = [i for i in range(start, stop) if cat[i][1][-1] == 0.0]
        full = ft.specs(kind, width, False)
        table = {}
        for i, j, r, _ in full:
            k = indices.get((int(i), int(j)), zero)
            if r != cat[k][1][-1]:
                raise ValueError("Calibration changed")
            table[int(i), int(j)] = k
        active[kind, width] = table
    out = {}
    for name, rec in t.items():
        for width in ("point", *ft.fs.WIDTHS):
            for which in ["both"] if width == "point" else ["two", "supply", "both"]:
                mix = []
                for i, w, kind, args in rec["mix"]:
                    if cat[i][0] != kind or list(cat[i][1]) != args:
                        raise ValueError("Different point catalog")
                    if (
                        width != "point"
                        and kind in ("two", "supply")
                        and which in ("both", kind)
                    ):
                        i = active[kind, width][tuple(args[:2])]
                    mix.append((i, w))
                out["/".join([name, width, which])] = dict(level=rec["scale"], mix=mix)
    return out


def evaluate(data, case, cat):
    ids, weights = zip(*case["mix"], strict=True)
    s = case["level"]
    if min(weights) < 0 or abs(sum(weights) - 1) > 1.0e-10:
        raise ValueError("Invalid weights")
    table = {}
    passed = dict(center=0, third=0, high=0, low=0, spin=0, fold=0)
    for k, (y, third) in data.items():
        pair = np.tensordot(weights, y[list(ids)], axes=1)
        if k in tj.scan.NAMES or k in tj.FOLDS:
            r = st.h.read(pair)
            passed["fold" if k in tj.FOLDS else "center"] += r["merged"]
            if k in ("34", "36"):
                pred = weights @ third[list(ids)]

                def errors(scale):
                    return np.array(
                        [
                            st.h.td.mixture.signed_error(v / scale, row)
                            for v, row in zip(pred, st.h.td.readings(), strict=True)
                        ]
                    )

                r["third"] = dict(
                    prediction=pred, original=errors(1.0), adjusted=errors(s)
                )
                passed["third"] += np.count_nonzero(abs(r["third"]["adjusted"]) <= 2.0)
        else:
            e = k.split("-")[-1]
            spin = k.startswith("spin")
            rows = (
                [r[-1] for r in tj.tc.fs.spin_labels()] if spin else st.p.ds.rows()[e]
            )
            pred = pair[:, 0] / pair[:, 1]
            z = st.p.ds.et.signed(rows, pred)
            idx = [
                i
                for i, row in enumerate(rows)
                if row["priority"] or e == "100" and i < 25
            ]
            r = dict(
                counts=pair,
                signed=z,
                prediction=pred,
                missed=[i for i in idx if abs(z[i]) > 1.0],
            )
            if k != "spin-alt":
                field = "spin" if spin else ("low" if e in ("16.5", "30") else "high")
                passed[field] += len(idx) - len(r["missed"])
        table[k] = r
    mass = {}
    for i, w in case["mix"]:
        kind, args = cat[i]
        key = kind if len(args) != 4 else kind + ("-full" if args[0] == 1 else "-slow")
        mass[key] = mass.get(key, 0.0) + w
    return dict(
        passed=passed,
        nominal=sum(passed.values()) - passed["fold"],
        mass=mass,
        scores=table,
        level=s,
        mix=case["mix"],
    )


def study():
    data, cat, ranges, docs = fj.inputs([*tj.KEYS, "spin-alt"])
    examples = fixed(cat, ranges)
    j = json.loads((ROOT / "joint.json").read_bytes())
    for name, r in j["tests"].items():
        if "example" in r:
            examples[name] = r["example"]
    out = dict(
        code=sha(__file__),
        docs=docs,
        prior=sha(tj.ROOT / "confirm.json"),
        joint=sha(ROOT / "joint.json"),
        tests={},
    )
    for name, case in examples.items():
        r = evaluate(data, case, cat)
        if "/point/" in name and r["nominal"] != 694:
            raise ArithmeticError("Old fit changed")
        if name in j["tests"]:
            fields = r["passed"]
            for field in (
                ["center", "third", "high", "low", "spin"]
                if name.endswith(("/nominal", "/both"))
                else []
            ):
                if (
                    fields[field]
                    != dict(center=384, third=40, high=154, low=84, spin=32)[field]
                ):
                    raise ArithmeticError("Score mismatch")
            if name.endswith("/both") and fields["fold"] != 256:
                raise ArithmeticError("Fold failed")
        out["tests"][name] = r
        print(
            name,
            r["nominal"],
            r["passed"],
            [r["scores"][k]["merged"] for k in tj.FOLDS],
            flush=True,
        )
    save(ROOT / "transfer.json", jsonable(out))


if __name__ == "__main__":
    study()
