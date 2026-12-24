"""Reprice the stored angular and critical joint certificates without optimizing."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys
import json
import numpy as np
from . import finite_joint as fj
from .data import save, sha
from .g_return import jsonable

tj = fj.tj
pe = tj.pe
ROOT = fj.ROOT


def screen():
    out = {}
    rows = tj.st.h.km.ROWS
    for kind, width in fj.ft.OPTIONS:
        folder = fj.ft.folder(kind, width)
        spec, data = tj.tp.read(folder)
        mask = np.ones(len(spec), bool)
        r = {}
        for n, floor, weights in [
            (
                "34",
                0.24914,
                [1.4950695754, 26.6630494342, 21.9466835039, 98.6976365489],
            ),
            (
                "36",
                0.24085,
                [1.9642169220, 33.0003871885, 37.3239746665, 95.5732210626],
            ),
        ]:
            y = data[n][0]
            m = pe.Q * pe.pair(y[:, 46], floor, "upper")
            for j, w in zip((96, 98, 99, 102), weights, strict=True):
                side = "lower" if j == 96 else "upper"
                m += pe.integer(w) * pe.pair(y[:, j], rows[j][side], side)
            pos = m > 0
            mask &= pos
            r[n] = dict(positive=int(pos.sum()), max_numerator=str(max(m)))
        r["common"] = int(mask.sum())
        r["individual"] = tj.test.individual(data)
        out[folder.name] = r
        print(
            folder.name,
            r["common"],
            r["individual"]["common"]["count"],
            len(r["individual"]["common"]["five"]),
            flush=True,
        )
    return out


def study(requested=()):
    result = dict(
        code=sha(__file__), source=sha(ROOT / "joint.json"), screen=screen(), tests={}
    )
    if list(requested) == ["--screen"]:
        save(ROOT / "verify.json", jsonable(result))
        return
    doc = json.loads((ROOT / "joint.json").read_bytes())
    data, _, ranges, docs = fj.inputs()
    if doc["docs"] != docs or doc["ranges"] != jsonable(ranges):
        raise ValueError("Changed survey")
    gs = fj.groups()
    for name in requested or [
        "point/envelope/nominal",
        "finite/free/nominal",
        "all/original/both",
        "all/free/both",
    ]:
        entry = doc["tests"][name]
        family, group, _ = name.split("/")
        use = data if family == "all" else fj.extract(data, fj.subset(ranges, family))
        t = entry.get("minimum", entry)
        proof = pe.verify(use, t["dual"], groups=gs[group])
        if "minimum" in entry and abs(proof["minimum_lower"] - t["estimate"]) > 1.0e-7:
            raise ArithmeticError("Unverified optimum")
        result["tests"][name] = proof
        print(name, proof["columns"], proof.get("minimum_lower"), flush=True)
        save(ROOT / "verify.json", jsonable(result))
        del use


if __name__ == "__main__":
    study(sys.argv[1:])
