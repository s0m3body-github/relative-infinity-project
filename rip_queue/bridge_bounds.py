"""Constrain the six-wave f correction over the entire stationary library."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import (
    bridge_library as lib,
    causal_bounds as cb,
    causal_integer as ci,
    packet_bound as pb,
)
from .data import save, sha
from .g_return import jsonable

ROOT = lib.ROOT
read = lib.m.c.read


def count(key, drop):
    return 1718 + len(key) * 64 - (22 + len(key)) * int(drop)


def inputs(data):
    names = {}
    for k in "AB":
        f = ROOT / f"change-{k}.npy"
        r = read(f.with_suffix(".json"))
        if (
            r["data"] != sha(f)
            or r["code"] != sha(lib.__file__)
            or r["source"] != sha(ROOT / f"switch-{k}.json")
        ):
            raise ValueError("Changed inputs")
        name = lib.m.c.KEYS[k] + "-toggle"
        names[name] = r["data"]
        data[name] = np.load(f, mmap_mode="r"), None
    return names


def study():
    arch = cb.tx.Archive()
    data, labels, a, b, _, _, docs = cb.assemble(arch)
    names = inputs(data)
    original = read(cb.ROOT / "bounds.json")["tests"]["full/0.0/merged/1718"]
    ids = [i for i, w in original["trial"]]
    result = dict(
        code=sha(__file__),
        docs=docs,
        files=names,
        prior=sha(cb.ROOT / "bounds.json"),
        limits={},
        tests={},
    )
    # Test the sign without any integrated Q cuts. The merged solutions are a subset.
    q = np.char.find(labels, "/105:") >= 0
    assert q.sum() == 44
    a[q] = 1.0
    for key, first, last in [
        ("A", "34-p2-toggle", "34-p2"),
        ("B", "36-p2", "36-p2-toggle"),
    ]:
        x = data[first][0][:, 105]
        y = data[last][0][:, 105]
        if not np.all((x[:, 1] == 1) & (y[:, 1] == 1)):
            raise ValueError("Expected unit denominators")
        obj = np.column_stack([np.nextafter(x[:, 0] - y[:, 0], -np.inf), x[:, 1]])
        t = pb.optimum(labels, a, b, obj, -1, ids)
        if any("/105:" in k for k, w in t["dual"]):
            raise ArithmeticError("Disputed scale")
        t["lower"] = pb.ceiling(data, t["dual"], obj, -1)
        if abs(t["lower"] - t["estimate"]) > 1.0e-7:
            raise ArithmeticError("Inconclusive price")
        t["integer"] = ci.verify(
            data,
            t["dual"],
            first,
            105,
            np.floor(t["lower"] * 1.0e8) / 1.0e8,
            True,
            last,
        )
        ids = sorted(set(ids) | {i for i, w in t["trial"]})
        result["limits"][key] = t
        print(key, t["lower"], t["estimate"], flush=True)
        save(ROOT / "bounds.json", jsonable(result))
    cb.pref.replace(labels, a, data, "merged")
    for chosen in ["A", "B", "AB"]:
        add = [k for key, k in zip("AB", names) if key in chosen]
        extra, x, s = cb.tj.scan.build({k: data[k] for k in add})
        l = np.r_[labels, np.array(extra)]
        mat = np.vstack([a, x])
        scal = np.r_[b, s]
        for drop in (False, True):
            mask = np.char.find(l, "/105:") >= 0
            assert len(l) - int(drop) * mask.sum() == 2 * count(chosen, drop)
            if drop:
                mat[mask] = 1.0
            use = np.ones(a.shape[1], bool)
            t = cb.game(mat, scal, ids, use)
            t["count"] = count(chosen, drop)
            if "trial" in t:
                i, v = zip(*t["trial"])
                if (
                    abs(sum(v) - 1) > 1.0e-10
                    or min(v) < 0
                    or not 0.75 <= t["level"] <= 1.25
                ):
                    raise ArithmeticError("Scale or probability")
                if min(mat[:, i] @ v + scal * t["level"]) <= 0:
                    raise ArithmeticError("Lost constraint")
                ids = sorted(set(ids) | set(i))
                t["scores"] = {
                    k: cb.p.st.h.read(sum(w * data[k][0][i] for i, w in t["trial"]))
                    for k in [*cb.p.NAMES, *names]
                }
            else:
                t["dual"] = [(l[i], w) for i, w in t["dual"]]
                if drop and any("/105:" in k for k, w in t["dual"]):
                    raise ArithmeticError("Q still in proof")
                t["proof"] = cb.proof(data, t["dual"], use, arch, None, "merged")
            tag = chosen + ("/absent" if drop else "/merged")
            result["tests"][tag] = t
            print(
                tag,
                t["count"],
                t.get("proof"),
                t.get("level"),
                len(t.get("trial", [])),
                flush=True,
            )
            save(ROOT / "bounds.json", jsonable(result))
        del mat


if __name__ == "__main__":
    study()
