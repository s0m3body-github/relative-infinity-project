"""Reconstruct strict signed bounds with integer arithmetic and no optimizer."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
import numpy as np
from . import causal_bounds as cb, packet_exact as pe
from .data import save, sha
from .g_return import jsonable

ROOT = cb.ROOT
Q = pe.Q


def verify(data, dual, atom, j, limit, lower=False, subtract=None):
    # Test a violation of the proposed bound with unit multiplier.
    target = data[atom][0][:, j]
    totals = pe.pair(target, limit, "upper" if lower else "lower") * Q
    if subtract is not None:
        other = data[subtract][0][:, j]
        if (
            not lower
            or j != 105
            or not np.all((other[:, 1] == 1) & (target[:, 1] == 1))
        ):
            raise ValueError("Difference requires unit denominators")
        # Require Q36 - Q34 <= limit and prove this is impossible.
        totals += pe.integer(other[:, 0]) * Q**2
    scale = 0
    for name, w in dual:
        key, side = name.split(":")
        k, *path = key.split("/")
        i = int(path[-1])
        if w <= 0 or side not in ("lower", "upper"):
            raise ValueError("Invalid sign")
        if len(path) == 2:
            if k not in ("34", "36") or path[0] != "n3":
                raise ValueError("Unknown observation")
            r = pe.st.h.td.readings()[i]
            sign = 1 if side == "upper" else -1
            scale += (
                sign
                * pe.integer(w)
                * (2 * pe.integer(r[side]) - pe.integer(r["observed"]))
            )
            term = -sign * Q * pe.integer(data[k][1][:, i])
        else:
            e = k.split("-")[-1]
            if k == "spin":
                r = pe.fs.spin_labels()[i][-1]
            elif k in cb.tj.tc.pc.KEYS:
                r = pe.st.p.ds.rows()[e][i]
            else:
                r = pe.st.h.km.ROWS[i]
            if not (r["priority"] or e == "100" and i < 25):
                raise ValueError("Unexpected measurement")
            if i == 105 and (j == 105 or name != "34-p2/105:lower"):
                raise ValueError("Unexpected absolute constraint")
            term = pe.pair(data[k][0][:, i], r[side], side)
        totals += pe.integer(w) * term
    k = int(np.argmax(totals))
    value = Fraction(totals[k], Q**3) + Fraction(scale, Q**2) * Fraction(
        5 if scale >= 0 else 3, 4
    )
    if value >= 0:
        raise ArithmeticError("No strict separation")
    return dict(
        observable=[atom, j],
        subtract=subtract,
        **({"floor": limit} if lower else {"ceiling": limit}),
        largest=str(value),
        closest=k,
        columns=len(totals),
        terms=len(dual),
    )


def study():
    data, _, ranges, docs = cb.fj.inputs()
    meta = cb.off.snap.read(cb.off.DIR / "manifest.json")
    for k, item in meta["files"].items():
        f = cb.off.DIR / (k + ".npy")
        if sha(f) != item["sha"]:
            raise ValueError("Changed detector")
        data[k] = np.load(f, mmap_mode="r"), None
    out = dict(code=sha(__file__), docs=docs, tests={}, sources={})
    for source in ("angles", "integral", "tolerance", "calibration", "targets"):
        f = ROOT / (source + ".json")
        out["sources"][source] = sha(f)
        saved = cb.off.snap.read(f)
        if saved["docs"] != docs:
            raise ValueError("Altered inputs")
        collection = saved["differences" if source == "targets" else "tests"]
        for key, t in collection.items():
            if source == "calibration" and not key.startswith("1718/"):
                continue
            if source == "integral" and not key.startswith("full/"):
                continue
            k, i = "34-p2", 105
            if source == "tolerance":
                k, j = key.split(":")[0].split("/")
                i = int(j)
            subtract = None
            lower = (
                source == "targets" or source == "calibration" and key.endswith("/-1")
            )
            if source == "targets":
                suffix = key.split("/")[-1].split("-34")[1]
                k, subtract = "36" + suffix, "34" + suffix
                if key.split("/")[-1] != k + "-" + subtract:
                    raise ValueError("Wrong atom pair")
            v = t["lower" if source == "targets" else "bound"]
            limit = (np.floor if lower else np.ceil)(v * 1.0e8) / 1.0e8
            result = verify(data, t["dual"], k, i, limit, lower, subtract)
            print(source, key, limit, result["closest"], flush=True)
            out["tests"][source + "/" + key] = result
            save(ROOT / "integer.json", jsonable(out))


if __name__ == "__main__":
    study()
