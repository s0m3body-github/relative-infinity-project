"""Crossed target differences, positive-energy flux and unprojected 2p response."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from pathlib import Path
import numpy as np
from . import (
    bridge_wave as w,
    bridge_background as bg,
    bridge_probe as probe,
    causal_sectors as cs,
)
from .data import save, sha
from .g_return import jsonable

ROOT = Path("build/target-bridge")
KEYS = {"A": "34-p2", "B": "36-p2"}
JS = (6, 4, 5, 7, 8, 9)
read = cs.snap.read
WEIGHT = np.array([0.25, 0.75])
KI2 = 2 * w.E / w.a.readout.HARTREE_EV


def effects(x):
    L, A, B, H = [x[k] for k in "LABH"]
    radial = (B - L + H - A) / 2
    remove = (L - A + B - H) / 2
    np.testing.assert_allclose(radial + remove, B - A, rtol=0.0, atol=1.0e-12)
    return dict(
        difference=B - A,
        radial=radial,
        remove_f=remove,
        radial_no_f=B - L,
        radial_f=H - A,
        add_f_low=A - L,
        add_f_high=H - B,
        interaction=H - B - A + L,
    )


def path(k, j):
    if k in KEYS:
        return Path(f"build/packet-test/full/parent-{KEYS[k]}-54.4-j{j}.npz")
    return ROOT / ("waves" if j in JS else "background") / f"{k}-{j}.npz"


def packet(k, j):
    f = path(k, j)
    if k not in KEYS:
        return (w if j in JS else bg).read(f, k, j)
    with np.load(f, allow_pickle=False) as rec:
        z = dict(rec)
    if (tuple(z["counts"]), int(z["j"]), float(z["energy"]), str(z["code"])) != (
        w.counts(k),
        j,
        w.E,
        sha(w.tb.__file__),
    ):
        raise ValueError("Incorrect earlier control")
    return z


def branch(x, j):
    idx, ell = x["labels"].T
    vis = x["visible"]
    levels = x["orbitals"][idx]
    is_p = idx == vis[2]
    masks = {"1s": idx == vis[0], "2s": idx == vis[1], "2p": is_p}
    for l, name in enumerate("spdf"):
        for tag, positive in (("continuum", True), ("other", False)):
            masks[name + "-" + tag] = (
                (~np.isin(idx, vis))
                & (levels[:, 0] == l)
                & ((levels[:, 2] > 0) == positive)
            )
    if not np.all(np.sum(list(masks.values()), axis=0) == 1):
        raise ValueError("Unassigned open exit")
    p = abs(x["start"]) ** 2
    np.testing.assert_allclose(p.sum(axis=1), [1.0, 1.0], rtol=0.0, atol=2.0e-6)
    spin = []
    for s in (0, 1):
        groups = {name: p[s, m].sum() for name, m in masks.items()}
        spin.append(
            dict(
                groups=groups,
                minus=p[s, is_p & (ell == j - 1)].sum(),
                plus=p[s, is_p & (ell == j + 1)].sum(),
            )
        )
    return dict(
        open=len(idx),
        spin=spin,
        channels={k: int(m.sum()) for k, m in masks.items()},
        direct=np.pi * (2 * j + 1) / KI2 * (WEIGHT @ p[:, is_p].sum(axis=1)),
    )


def independent():
    result = {}
    for key in probe.KEYS:
        file = ROOT / "probes" / (key + ".json")
        t = read(file)
        if (
            tuple(t["counts"]) != probe.config(key).counts
            or t["code"] != sha(probe.__file__)
            or not t["defect"] < 2.0e-6
        ):
            raise ArithmeticError("Wrong probe")
        p = 0.0
        err = 0.0
        for a, l, spins, first in t["columns"]:
            z = np.array([complex(*u) for u in spins])
            if key == "repeat" and path("H", 6).exists():
                x = packet("H", 6)
                i = list(map(tuple, x["labels"])).index((a, l))
                err = max(
                    err, max(abs(z - x["start"][:, i])), abs(first - x["born"][i].imag)
                )
            if a == t["visible"][2]:
                p += WEIGHT @ abs(z) ** 2
        if err > 1.0e-8:
            raise ArithmeticError("Independent solver mismatch")
        result[key] = dict(
            sha=sha(file),
            direct=np.pi * 13 / KI2 * p,
            methods=t["methods"],
            error=err if key == "repeat" and path("H", 6).exists() else None,
        )
    return result


def study():
    result = dict(
        code=sha(__file__), checks=independent(), inputs={}, rows={}, effects={}
    )
    print("J6 controls", result["checks"], flush=True)
    for j in JS:
        table = {}
        for k in "LABH":
            if not path(k, j).exists():
                continue
            table[k] = branch(packet(k, j), j)
            result["inputs"][path(k, j).name] = sha(path(k, j))
        result["rows"][str(j)] = table
        q = {k: t["direct"] for k, t in table.items()}
        if len(q) == 4:
            result["effects"][str(j)] = effects(q)
        print(j, q, flush=True)
    if len(result["effects"]) == 6:
        result["total"] = effects(
            {k: sum(t[k]["direct"] for t in result["rows"].values()) for k in "LABH"}
        )
        print(result["total"])
        save(ROOT / "compare.json", jsonable(result))


if __name__ == "__main__":
    study()
