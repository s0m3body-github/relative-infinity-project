"""Common probabilities and independent third-shell scale sensitivity."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
import sys
import numpy as np
from . import g_table as tab, bridge_expanded as big, packet_threshold as pt
from .g_return import jsonable
from .data import save, sha

cb, ROOT = big.cb, tab.ROOT


def third(panels):
    labels, m, b = [], [], []
    for key, (_, h) in panels.items():
        for i, row in enumerate(tab.p.third.td.readings()):
            labels.extend([f"{key}/n3/{i}:" + side for side in ("lower", "upper")])
            m.extend([h[:, i], -h[:, i]])
            b.extend(
                [row["observed"] - 2 * row["lower"], 2 * row["upper"] - row["observed"]]
            )
    return labels, np.array(m), np.array(b)


def pick(labels, n, mode, extra):
    if (
        n not in (694, 950, 1718)
        or mode not in ("merged", "absent", "relative")
        or extra not in ("all", "none", "single")
    ):
        raise ValueError((n, mode, extra))
    idx = np.arange(len(labels))
    use = (idx < 2 * max(n, 950)) | (idx >= 2 * 1718)
    if n == 694:
        use &= ~np.isin([k.split("/")[0] for k in labels], cb.tj.FOLDS)
    if mode == "relative":
        use &= ~np.array([big.cal.absolute(k) for k in labels])
    elif mode == "absent":
        use &= np.char.find(labels, "/105:") < 0
    if extra != "all":
        use &= np.array(
            [
                not k.startswith("atom-")
                or "/n3/" not in k
                or (extra == "single" and k.startswith("atom-H/n3/17:"))
                for k in labels
            ]
        )
    return use


def setup(scope, arch):
    if scope not in ("base", "full"):
        raise ValueError(scope)
    data, l, a, b, _, _, docs = cb.assemble(arch)
    files = big.inputs(data, "LH")
    tags = ["A", "H"] + (["A4", "H4"] if scope == "full" else [])
    tab.inputs(data, tags)
    for k, parent in zip(("A", "H"), ("34-p2", "target-H"), strict=True):
        err = np.max(abs(data["atom-" + k][0] - data[parent][0]))
        if err > 1e-8:
            raise ArithmeticError((k, err))
        files["error-" + k] = err
    atoms = ["atom-" + k for k in tags]
    for k in atoms:
        files[k] = sha(ROOT / (k + ".json"))
    rows, x, c = cb.tj.scan.build(
        {k: data[k] for k in ["target-L", "atom-H", *atoms[2:]]}
    )
    add, y, d = third({k: data[k] for k in atoms})
    assert len(rows) == len(tags) * 128 and len(add) == 40 * len(tags)
    return (
        data,
        np.r_[l, rows, add],
        np.vstack([a, x, y]),
        np.r_[b, c, d],
        dict(docs=docs, files=files),
    )


def proof(data, l, mat, b, arch, seed):
    mask = np.ones(mat.shape[1], bool)
    t = cb.game(mat, b, seed, mask)
    if "trial" in t:
        ids, w = zip(*t["trial"])
        if min(w) < 0 or not 0.75 <= t["level"] <= 1.25 or abs(sum(w) - 1) > 1.0e-10:
            raise ArithmeticError("Invalid trial")
        t["signed_margin"] = mat[:, ids] @ w + b * t["level"]
        if min(t["signed_margin"]) <= 0:
            raise ArithmeticError("No strict trial")
        t["third"] = {
            k: tab.p.third.score(sum(v * h[i] for i, v in t["trial"]), t["level"])
            for k, (_, h, *_) in data.items()
            if k.startswith("atom-") or k in ("34", "36")
        }
        t["scores"] = {
            k: cb.p.st.h.read(sum(v * data[k][0][i] for i, v in t["trial"]))
            for k in data
            if k.startswith("atom-") or k == "target-L" or k in cb.p.NAMES
        }
    else:
        t["dual"] = [(l[i], v) for i, v in t["dual"]]
        t["proof"] = cb.proof(data, t["dual"], mask, arch, None, "merged")
    return t


def minimum(data, l, mat, b, seed):
    t = pt.threshold(l, mat, b, seed)
    v, c = cb.search.paths.upper(data, t["dual"], "merged")
    if c <= 0:
        raise ArithmeticError("Unexpected calibration sign")
    t["lower"] = np.nextafter(float(-Fraction(max(v)) / c), -np.inf)
    t["coefficient"] = str(c)
    if abs(t["lower"] - t["estimate"]) > 1.0e-7:
        raise ArithmeticError("No sharp bound")
    return t


def study(scope):
    arch = cb.tx.Archive()
    data, l, a, b, meta = setup(scope, arch)
    out = dict(**meta, code=sha(__file__), search=sha(ROOT / "search.md"), tests={})
    seed = set(arch.index) | {i for i, w in tab.rec.frozen()[tab.rec.COMMON]["mix"]}
    path = ROOT / f"scale-{scope}.json"
    for n in (1718, 950, 694):
        for mode in (
            ("merged", "absent", "relative") if n == 1718 else ("merged", "absent")
        ):
            for extra in ("none", "all", "single"):
                use = pick(l, n, mode, extra)
                mat = a[use]
                labels, s = l[use], b[use]
                name = f"{n}/{mode}/{extra}"
                t = proof(data, labels, mat, s, arch, sorted(seed))
                t["count"] = len(s) // 2
                t["labels"] = labels
                out["tests"][name] = t
                seed.update(i for i, w in t.get("trial", []))
                print(
                    scope,
                    name,
                    t["count"],
                    t.get("proof", {}).get("maximum"),
                    t.get("level"),
                    len(t.get("trial", [])),
                    [k for k, w in t.get("dual", []) if "/n3/" in k],
                    flush=True,
                )
                save(path, jsonable(out))
                if extra != "none" and (
                    "trial" in t or "trial" in out["tests"][f"{n}/{mode}/none"]
                ):
                    try:
                        z = minimum(data, labels, mat, s, sorted(seed))
                    except ArithmeticError as er:
                        if "infeasible" not in str(er).lower():
                            raise
                        print("restricted start failed", er, flush=True)
                    else:
                        t["minimum"] = z
                        seed.update(i for i, w in z["trial"])
                        print(
                            "minimum",
                            z["lower"],
                            [k for k in z["tight"] if "/n3/" in k],
                            flush=True,
                        )
                        save(path, jsonable(out))
                del mat


if __name__ == "__main__":
    study(sys.argv[1])
