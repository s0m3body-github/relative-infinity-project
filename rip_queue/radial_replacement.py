"""Integer-checked common stationary tests on both seven-g targets."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
import numpy as np
from . import radial_weight as w, radial_library as lib
from .data import save, sha
from .g_return import jsonable

r, b, g, ROOT = w.r, w.b, w.g, w.ROOT


def corner(names, choice):
    if choice == "both":
        return np.ones(len(names), bool)
    skip = {"old": "7", "seven": "4"}
    if choice not in skip:
        raise ValueError(choice)
    return ~np.array(
        [
            name.startswith(tuple("atom-" + k + skip[choice] + "/" for k in "AH"))
            for name in names
        ]
    )


def system():
    arch = g.cb.tx.Archive()
    data, l, a, q, meta = g.setup("full", arch)
    trial = r.rec.read(g.ROOT / "isolate.json")
    if meta["files"] != trial["files"]:
        raise ValueError("Changed inputs")
    previous = r.rec.read(g.ROOT / "scale-full.json")["tests"]
    seed = set(arch.index) | {
        i
        for t in [*previous.values(), *trial["tests"].values(), trial["ratio"]]
        for i, v in t.get("trial", [])
    }
    new = {"atom-" + k + "7": tuple(lib.load(k, 7, ["counts", "third"])) for k in "AH"}
    lr, x, v = g.cb.tj.scan.build(new)
    lt, z, p = g.third(new)
    if len(lr) != 256 or len(lt) != 80:
        raise ValueError("Wrong number of rows")
    return data | new, np.r_[l, lr, lt], np.vstack([a, x, z]), np.r_[q, v, p], seed


def fit(data, labels, a, q, seed, omit=()):
    allowed = np.ones(a.shape[1], bool)
    allowed[list(omit)] = False
    t = g.cb.game(a, q, sorted(seed), allowed)
    t.update(count=len(labels) // 2, omit=list(omit))
    if "trial" in t:
        ids, v = zip(*t["trial"])
        if set(ids) & set(omit):
            raise ValueError("Unexpected path")
        seed.update(ids)
        t["exact"] = b.exact.feasible(data, dict(t, labels=labels))
        t["scores"] = {}
        t["third"] = {}
        for name, (y, h, *_) in data.items():
            if name.startswith("atom-") or name == "target-L" or name in g.cb.p.NAMES:
                t["scores"][name] = g.cb.p.st.h.read(
                    sum(m * y[i] for i, m in t["trial"])
                )
                if name.startswith("atom-") or name in ("34", "36"):
                    t["third"][name] = g.tab.p.third.score(
                        np.array(v) @ h[list(ids)], t["level"]
                    )
    else:
        dual = t["dual"] = [(labels[i], m) for i, m in t["dual"]]
        if not omit and all("/105:" not in lab for lab, m in dual):
            proof = t["exact"] = b.exact.witness(data, dual)
        else:
            # With direct Q constraints use the established merged endpoints.
            total = scale = 0
            for label, m in dual:
                col, c = b.exact.term(data, label)
                if m <= 0:
                    raise ValueError("Negative coefficient")
                z = b.exact.pe.integer(m)
                total += z * col
                scale += z * c
            Q = b.exact.Q
            top = int(np.max(total[allowed]))
            bound = Fraction(top, Q**3) + Fraction(scale, Q**2) * Fraction(
                5 if scale >= 0 else 3, 4
            )
            proof = t["exact"] = dict(
                maximum=str(bound), columns=int(allowed.sum()), terms=len(dual)
            )
        if Fraction(proof["maximum"]) >= 0:
            raise ArithmeticError("Inconclusive price")
    return t


def study():
    r.verify("replacement")
    data, l, a, q, seed = system()
    path = ROOT / "replacement.json"
    result = dict(
        code=sha(__file__),
        freeze=sha(ROOT / "replacement.sha256"),
        files={k: sha(ROOT / f"library-{k}7.json") for k in "AH"},
        tests={},
    )

    def run(choice, n, mode, omit=()):
        key = f"{choice}/{n}/{mode}" + ("/omit" if omit else "")
        mask = g.pick(l, n, mode, "all") & corner(l, choice)
        count = mask.sum() // 2
        if mode == "merged" and count != {694: 1030, 950: 1286, 1718: 2054}[n] + 168 * (
            choice == "both"
        ):
            raise ValueError("Panel")
        t = result["tests"][key] = fit(data, l[mask], a[mask], q[mask], seed, omit)
        print(
            key,
            count,
            len(t.get("trial", [])),
            t.get("level"),
            float(Fraction(t["exact"].get("maximum", "0"))),
            flush=True,
        )
        save(path, jsonable(result))
        return "trial" in t

    for choice in ("seven", "both"):
        for n in (694, 950, 1718):
            if run(choice, n, "absent"):
                run(choice, n, "merged")
    for mode in ("merged", "absent"):
        if run("old", 694, mode, (12, 13)):
            break
    mask = g.pick(l, 950, "absent", "all") & corner(l, "old")
    old = r.rec.read(ROOT / "weights.json")["tests"]["others"]["results"]["gap-lower"]
    select = {name for name, m in old["dual"]}
    obj = w.u.objective(w.direction("gap", a.shape[1]))
    z = w.u.search(data, l[mask], a[mask], q[mask], seed, select, obj)
    result["folded"] = dict(z, count=mask.sum() // 2)
    print("folded", mask.sum() // 2, z["lower"], flush=True)
    save(path, jsonable(result))
    if z["lower"] <= 0:
        run("old", 950, "absent", (12, 13))


if __name__ == "__main__":
    study()
