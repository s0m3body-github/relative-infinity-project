"""Complete stationary libraries on both new targets and profile the angular constraint."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys
import numpy as np
from . import bridge_bounds as b, bridge_full as f, causal_calibration as cal
from .g_return import jsonable
from .data import save, sha

ROOT, cb, off = b.ROOT, b.cb, b.lib.off


def keep(n, relative):
    if n not in (694, 950, 1718):
        raise ValueError("Invalid scope")
    return n - {694: 6, 950: 10, 1718: 22}[n] * (24 if relative else 1)


def library(key):
    source = ROOT / f"full-{key}.json"
    prior = b.read(source)
    rc = {}
    d = f.detector(key, rc)
    if jsonable(rc["paired"]) != prior["paired"]:
        raise ValueError("Changed packets")
    cat = off.fr.catalog()
    table = [
        np.stack([d.counts(*off.fr.scatter(d.packets, event)) for event in cat[:159]])
    ]
    balance = 0.0
    for group, spec, factory in off.batches(cat):
        if factory is None:
            r = off.st.evaluate(d, spec, coupled=group == "supply")
        else:
            r = off.tj.tp.evaluate(d, spec, factory=factory)
        balance = max(balance, r["defect"])
        table.append(r["counts"])
    y = np.concatenate(table)
    if len(y) != 182069 or not np.isfinite(y).all() or np.min(y[:, :, 1]) <= 0:
        raise ValueError("Invalid trial panel")
    cases = b.read(f.cs.ROOT / "confirm.json")["tests"]
    ids = {i for t in cases.values() for i, w in t["mix"]}
    errors = [
        np.max(abs(y[i] - d.counts(*off.fr.scatter(d.packets, cat[i]))))
        for i in sorted(ids)
    ]
    for name, r in cases.items():
        if float(name.split("/")[1]):
            continue
        obs = sum(mass * y[i] for i, mass in r["mix"])
        errors.append(np.max(abs(obs - np.array(prior["tests"][name]["counts"]))))
    if max(errors) > 1.0e-9:
        raise ArithmeticError("Inconsistent library")
    file = ROOT / f"target-{key}.npy"
    np.save(file, y)
    info = dict(
        code=sha(__file__),
        source=sha(source),
        data=sha(file),
        checked=len(ids),
        balance=balance,
        error=max(errors),
    )
    save(file.with_suffix(".json"), jsonable(info))
    print(key, info, flush=True)


def inputs(data, keys="LH"):
    names = {}
    for k in keys:
        file = ROOT / f"target-{k}.npy"
        r = b.read(file.with_suffix(".json"))
        if (
            r["data"] != sha(file)
            or r["code"] != sha(__file__)
            or r["source"] != sha(ROOT / f"full-{k}.json")
        ):
            raise ValueError("Changed inputs")
        name = "target-" + k
        names[name] = r["data"]
        data[name] = np.load(file, mmap_mode="r"), None
    return names


def profile(key):
    archive = cb.tx.Archive()
    data, labels, a, scale, _, _, docs = cb.assemble(archive)
    if key == "36-p2-toggle":
        files = b.inputs(data)
    else:
        files = inputs(data, key[-1])
    y = data[key][0][:, 96]
    folded = np.isin([k.split("/")[0] for k in labels], cb.tj.FOLDS)
    absolute = np.array([cal.absolute(k) for k in labels])
    integral = np.char.find(labels, "/105:") >= 0
    seed = archive.index.copy()
    prior = ROOT / "bounds.json"
    seed.extend(i for i, w in b.read(prior)["tests"]["A/merged"]["trial"])
    result = dict(
        code=sha(__file__), files=files, docs=docs, prior=sha(prior), tests={}
    )
    path = ROOT / f"profile-{key}.json"
    for n, relative in [(1718, False), (950, False), (694, False), (1718, True)]:
        use = np.arange(len(labels)) < 2 * max(n, 950)
        if n == 694:
            use &= ~folded
        use &= ~(absolute if relative else integral)
        assert use.sum() == 2 * keep(n, relative)
        name = str(n) + ("/relative" if relative else "/original")
        t = b.pb.optimum(labels[use], a[use], scale[use], y, 1, seed)
        t["bound"] = b.pb.ceiling(data, t["dual"], y, 1)
        if abs(t["bound"] - t["estimate"]) > 1.0e-7:
            raise ArithmeticError("Inconclusive price")
        if any("/105:" in k or (relative and cal.absolute(k)) for k, w in t["dual"]):
            raise ArithmeticError("Unexpected calibration")
        t["integer"] = b.ci.verify(
            data, t["dual"], key, 96, np.ceil(t["bound"] * 1.0e8) / 1.0e8
        )
        seed = sorted(set(seed) | {i for i, w in t["trial"]})
        result["tests"][name] = t
        print(name, t["bound"], t["estimate"], flush=True)
        save(path, jsonable(result))


if __name__ == "__main__":
    if sys.argv[1] == "library":
        library(sys.argv[2])
    elif sys.argv[1] == "profile":
        profile(sys.argv[2])
    else:
        raise ValueError("Choose library or profile")
