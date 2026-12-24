"""Price every allowed event after solving each smaller detector problem."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import causal_offsets as off, causal_search as search
from .data import save, sha
from .g_return import jsonable

tx, tj, p, ROOT = off.tx, off.tj, off.p, off.ROOT
fj = tx.fr.tx.fj
pref = search.paths.pref


def game(a, b, seed, allowed, scale=None):
    if scale is None:
        scale = np.maximum(np.max(abs(a), axis=1), abs(b))
    if min(scale) <= 0 or not allowed.any():
        raise ValueError("Invalid scale or event set")
    ids = np.unique(seed)
    ids = ids[allowed[ids]]
    if not len(ids):
        raise ValueError("No allowed seed")
    rows = np.argsort((a[:, ids].mean(axis=1) + b) / scale)[:180]
    for step in range(150):
        n = len(ids)
        m = a[np.ix_(rows, ids)] / scale[rows, None]
        r = tj.scan.h.linprog(
            np.r_[np.zeros(n + 1), -1.0],
            A_ub=np.c_[-m, -b[rows] / scale[rows], np.ones(len(rows))],
            b_ub=np.zeros(len(rows)),
            A_eq=[np.r_[np.ones(n), 0.0, 0.0]],
            b_eq=[1.0],
            bounds=[(0, None)] * n + [(0.75, 1.25), (None, None)],
            method="highs",
            options={
                "primal_feasibility_tolerance": 1.0e-10,
                "dual_feasibility_tolerance": 1.0e-10,
            },
        )
        if not r.success:
            raise ArithmeticError(r.message)
        w = r.x[:-2]
        s = r.x[-2]
        used = w > 0
        margin = (a[:, ids[used]] @ w[used] + s * b) / scale
        if min(margin) > 1.0e-10:
            return dict(
                iterations=step + 1,
                trial=list(zip(ids[used], w[used], strict=True)),
                level=s,
                margin=min(margin),
            )
        # A negative dual on just these rows already excludes all allowed columns.
        if r.fun > 0:
            q = -r.ineqlin.marginals / scale[rows]
            nonzero = q > 0
            c = q @ b[rows]
            price = q[nonzero] @ a[rows[nonzero]] + max(0.75 * c, 1.25 * c)
            price[~allowed] = -np.inf
            if price.max() < -1.0e-11:
                return dict(
                    iterations=step + 1,
                    upper=price.max(),
                    dual=list(zip(rows[nonzero], q[nonzero], strict=True)),
                )
            ids = np.union1d(
                ids, np.argsort(price)[-24:][price[np.argsort(price)[-24:]] > 0]
            )
        rows = np.union1d(rows, np.argsort(margin)[:40])
    raise ArithmeticError("Inconclusive price")


def assemble(arch):
    data, _, ranges, docs = fj.inputs()
    names = list(off.snap.read(off.DIR / "manifest.json")["files"])
    manifest = off.snap.read(off.DIR / "manifest.json")
    if len(names) != 12 or manifest["meta"]["archive"] != arch.files:
        raise ValueError("Incomplete panel")
    names = sorted(names, key=lambda k: (k.split("-")[-1], k))
    for k in names:
        file = off.DIR / (k + ".npy")
        if sha(file) != manifest["files"][k]["sha"]:
            raise ValueError("Changed offset")
        data[k] = (np.load(file, mmap_mode="r"), None)
    base, l, a, b = search.system(data, names)
    if a.shape != (2 * (950 + 12 * 64), len(allowed(ranges, arch, "full"))):
        raise ArithmeticError("Changed conditions")
    return base, l, a, b, ranges, names, docs


def allowed(ranges, arch, group):
    mask = np.zeros(max(v[1] for v in ranges.values()), bool)
    mask[fj.subset(ranges, "all" if group == "full" else "finite")] = True
    if group == "pulse":
        mask[arch.point] = True
    return mask


def proof(use, dual, mask, arch, small, name):
    v, c = search.paths.upper(use, dual, name)
    if small is not None:
        w, k = search.paths.upper(small, dual, name)
        if c != k:
            raise ArithmeticError("Scale changed")
        v[arch.point] = w[[arch.index.index(i) for i in arch.point]]
    up = search.paths.cert.up
    high = up(
        v + up(float(c * (search.Fraction(5, 4) if c >= 0 else search.Fraction(3, 4))))
    )
    maximum = high[mask].max()
    if maximum >= 0:
        raise ArithmeticError("Unconfirmed exclusion")
    return dict(maximum=maximum, columns=mask.sum(), coefficient=str(c))


def study():
    arch = tx.Archive()
    data, labels, a, b, ranges, names, docs = assemble(arch)
    ix = [arch.index.index(i) for i in arch.point]
    scale = np.maximum(np.max(abs(a), axis=1), abs(b))
    out = dict(
        code=sha(__file__),
        docs=docs,
        files=arch.files,
        offsets=sha(off.DIR / "manifest.json"),
        names=names,
        tests={},
    )
    seed = arch.index.copy()
    for group, step in [
        ("full", 0),
        ("finite", 0),
        ("pulse", 1),
        ("pulse", 2),
        ("pulse", 3),
    ]:
        use = allowed(ranges, arch, group)
        panel = arch.panel(step)
        small, l, x, s = search.system(panel, names)
        np.testing.assert_array_equal(l, labels)
        np.testing.assert_array_equal(s, b)
        for name in ("merged", "williams", "absent"):
            pref.replace(
                labels, a, data, "williams" if name == "williams" else "merged"
            )
            if step:
                pref.replace(
                    l, x, small, "williams" if name == "williams" else "merged"
                )
                a[:, arch.point] = x[:, ix]
            for count in (950, 1334, 1718):
                if (
                    not step
                    and count == 950
                    and (group != "finite" or name != "williams")
                ):
                    continue
                key = f"{group}/{p.WIDTHS[step]}/{name}/{count}"
                # Drop the Q constraints by making their margins constant positive.
                if name == "absent":
                    a[np.char.find(labels, "/105:") >= 0] = 1.0
                t = game(a[: 2 * count], b[: 2 * count], seed, use, scale[: 2 * count])
                if "trial" in t:
                    i, w = zip(*t["trial"])
                    if (
                        abs(sum(w) - 1) > 1.0e-10
                        or min(w) < 0
                        or not use[list(i)].all()
                    ):
                        raise ArithmeticError("Unnormalized trial")
                    seed = list(set(seed) | set(i))
                    h = (a[:, i] @ w + t["level"] * b) / scale
                    t["signed_margin"] = h
                    t["other_passes"] = (h.reshape(-1, 2).min(axis=1) >= 0).sum()
                else:
                    t["dual"] = [(labels[j], w) for j, w in t["dual"]]
                    if name == "absent" and any("/105:" in k for k, w in t["dual"]):
                        raise ArithmeticError("Integral still in proof")
                    t["proof"] = proof(
                        data, t["dual"], use, arch, small if step else None, name
                    )
                out["tests"][key] = t
                print(
                    key,
                    t["iterations"],
                    t.get("proof", {}).get("maximum"),
                    t.get("level"),
                    len(t.get("trial", [])),
                    t.get("other_passes"),
                    flush=True,
                )
                save(ROOT / "bounds.json", jsonable(out))
                if "proof" in t:
                    break


if __name__ == "__main__":
    study()
