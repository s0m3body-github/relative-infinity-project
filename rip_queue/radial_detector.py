"""Rebuild full angular and third-shell detectors at fixed return probabilities."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys, json
from pathlib import Path
from functools import cache
from types import SimpleNamespace
import numpy as np
from . import radial_wave as w, g_forty as f, g_terms, g_marks
from .data import save, sha
from .g_return import jsonable

ROOT = Path("build/g-radial")
rec, p = f.rec, f.p
NAME = "fixed/0.0/merged/2053"
NOMINAL = w.ENERGY["c"]


def verify(which):
    for line in (ROOT / (which + ".sha256")).read_text().splitlines():
        digest, file = line.split()
        if sha(file) != digest:
            raise ValueError(f"Changed input {file}")


def freeze():
    verify("frozen")
    t = f.trial()
    norm = sum(v for _, v in t["trial"])
    if (
        len(t["trial"]) != 52
        or abs(norm - 1) > 1.0e-12
        or min(v for _, v in t["trial"]) <= 0
    ):
        raise ValueError("Wrong trial")
    return dict(mix=[(i, v / norm) for i, v in t["trial"]], level=t["level"])


def old(k, n):
    if n not in (0, 4):
        raise ValueError(n)
    return f.trial()["scores"]["atom-" + k + ("4" if n else "")]


def rows():
    return p.cs.st.h.km.ROWS


def path(k, n, e, j):
    if n in (0, 4) and e == NOMINAL:
        return rec.path(k, j, n)
    filename = w.name(k, n, e, j)
    matches = [
        p
        for p in ROOT.glob("*/" + filename)
        if p.parent.name == "local" or p.parent.name.startswith("brain")
    ]
    if len(matches) != 1:
        raise FileNotFoundError((filename, matches))
    return matches[0]


def wave(k, n, e, j):
    if n in (0, 4) and e == NOMINAL:
        return rec.sector(k, j, n)
    file = path(k, n, e, j)
    if file.parent.name != "local":
        manifest = (file.parent / "files.sha256").read_text().splitlines()
        if sha(file) + "  ./" + file.name not in manifest:
            raise ValueError(f"Missing remote digest {file}")
    return w.read(file, k, n, e, j)


def assemble(k, n, subset=None):
    """For the smaller probes replace only the requested waves on the four-g atom."""
    if subset is None:
        if n in (0, 4):
            return rec.assemble(k, "base" if n == 0 else "full")
        if n != 7:
            raise ValueError("A complete detector requires a common target")
        select = set(range(113))
    else:
        select = set(subset)
        if not select or not select <= set(w.PIVOT):
            raise ValueError(subset)
    archive = rec.assemble(k, "base") if k == "A" and n == 0 else None
    base = rec.assemble(k, "full")
    d = base.d
    cfg = w.config(k, n)
    direct = json.loads(json.dumps(rec.born.calculate(d.n, ROOT, config=cfg)))
    info = rec.gen.low_target(max(cfg.inner, cfg.bound_radius))
    np.testing.assert_allclose(
        info["energies"], d.run["target"]["energies"], atol=2.0e-10, rtol=0.0
    )
    if subset is None:
        d.run["target"] = info
        base.direct = direct
        base.inputs["counts"] = cfg.counts
    else:
        base.inputs["substituted"] = dict(counts=cfg.counts, sectors=sorted(select))
    err = defect = 0.0
    per_j = {}
    for j in sorted(select):
        z = wave(k, n, NOMINAL, j)
        file = path(k, n, NOMINAL, j)
        np.testing.assert_array_equal(z["visible"], rec.gen.LOW)
        np.testing.assert_allclose(
            z["orbitals"], info["spectrum"], rtol=0.0, atol=2.0e-10
        )
        channels = w.a.scattering.channel_list(rec.gen.TARGET, j)
        limit = rec.gen.TARGET[0].energy + NOMINAL / w.a.readout.HARTREE_EV
        opened = [(a, l) for a, l in channels if rec.gen.TARGET[a].energy < limit]
        np.testing.assert_array_equal(z["labels"], opened)
        v = np.max(abs((abs(z["start"]) ** 2).sum(axis=1) - 1))
        if "defects" in z:
            v = max(v, max(z["defects"]))
        defect = max(defect, v)
        if j in d.packets:
            d.packets[j] = z
        if archive is None:
            cols = rec.f.t.columns(z, j)
            computed = z["born"]
        else:
            cols = archive.d.run["partials"]["54.4"][str(j)]["columns"]
            computed = {
                list(map(tuple, z["labels"])).index((a, l)): 1j * first
                for a, l, _, first in archive.blocks[j]
            }
        d.run["partials"]["54.4"][str(j)] = dict(columns=cols)
        index = {tuple(t): i for i, t in enumerate(z["labels"])}
        block = base.blocks[j] = []
        for a, l, first in base.direct["born"][str(j)]:
            i = index[a, l]
            err = max(err, abs(computed[i] - 1j * first))
            block.append((a, l, z["start"][:, i], first))
        base.inputs["files"][str(j)] = [str(file), sha(file)]
        per_j[j] = dict(
            open=len(opened),
            defect=v,
            solver=list(z["methods"]) if "methods" in z else ["probes"],
        )
    if defect >= 1.0e-7 or err >= 1.0e-9:
        raise ArithmeticError((k, n, defect, err))
    for j, meta in per_j.items():
        base.inputs["methods"][j] = meta
    base.inputs.update(
        defect=max(t["defect"] for t in base.inputs["methods"].values()), born_error=err
    )
    # The independent J=6 check of the four-g atom does not apply to a new basis.
    del base.inputs["independent"]
    base.d = p.cs.fr.fa.Direct(d.n, d.e, d.packets, d, d.run)
    return base


@cache
def catalog():
    return p.cs.fr.catalog()


def amplitudes(atom, t):
    """Store the input columns, giving the aperture calculation a fixed binary record."""
    d = atom.d
    ids, mass = zip(*t["mix"])
    labels = []
    cols = []
    index = {}
    for j in range(113):
        for a, l, s, u, first in d.run["partials"]["54.4"][str(j)]["columns"]:
            if a == 0:
                continue
            index[j, a, l] = len(cols)
            labels.append((j, a, l))
            cols.append([complex(*s), complex(*u), 1j * first])
    z = np.zeros((len(ids), len(cols), 2), complex)
    inc = np.zeros(z.shape, float)
    flux = 0.0
    for h, i in enumerate(ids):
        change, release = p.cs.fr.scatter(d.packets, catalog()[i])
        for j, q in d.packets.items():
            b = q["start"] + change[j][0]
            flux = max(flux, np.max(abs((abs(b) ** 2 + release[j]).sum(axis=1) - 1)))
            for ix, (a, l) in enumerate(q["labels"]):
                if a not in q["visible"][1:]:
                    continue
                dest = index[j, list(q["visible"]).index(a), l]
                z[h, dest] = change[j][0, :, ix]
                inc[h, dest] = release[j][:, ix]
    if flux > 1.0e-7:
        raise ArithmeticError(flux)
    a = d.run["target"]
    return dict(
        ids=ids,
        mass=mass,
        labels=labels,
        cols=cols,
        delta=z,
        inc=inc,
        ki=d.ki,
        speeds=d.speed[0],
        edge=a["edge"],
        overlaps=a["overlaps"],
        flux=flux,
    )


def suffix(k, n, which):
    if which not in ("full", "pivot"):
        raise ValueError(which)
    return f"{which}-{k}{n}"


def study(k, n, which):
    name = suffix(k, n, which)
    t = freeze()
    atom = assemble(k, n, None if which == "full" else w.PIVOT)
    prior = (
        rec.frozen() | g_terms.seventh.frozen() if n == 7 and which == "full" else {}
    )
    result = p.predict(atom, {NAME: t, **prior})
    test = result["tests"][NAME]
    if which == "full" and n in (0, 4):
        earlier = old(k, n)
        tag = "atom-" + k + ("4" if n else "")
        np.testing.assert_allclose(
            earlier["counts"], test["counts"], atol=1.0e-10, rtol=0
        )
        np.testing.assert_allclose(
            f.trial()["third"][tag]["prediction"],
            test["third"]["prediction"],
            atol=1.0e-10,
            rtol=0.0,
        )
    if which == "pivot" and k == "H" and n == 0:
        ref = rec.read(rec.ROOT / "forty.json")["direct_replay"]
        np.testing.assert_allclose(
            ref["counts"], test["counts"], rtol=0.0, atol=1.0e-10
        )
    path = ROOT / (name + ".npz")
    np.savez_compressed(path, **amplitudes(atom, t))
    result.update(
        code=sha(__file__),
        freeze=sha(ROOT / "frozen.sha256"),
        reference=rows(),
        inputs=atom.inputs,
        amplitudes=sha(path),
        scope=which,
        radial=n,
        target=k,
        thresholds=[t["level"] * g_marks.edge(), t["level"] * g_marks.native()["edge"]],
    )
    save(ROOT / (name + ".json"), jsonable(result))
    print(
        name,
        test["merged"],
        test["missed"],
        test["prediction"][61],
        test["third"]["prediction"][17],
        test["third"]["adjusted"]["missed"],
        flush=True,
    )


def load(k, n, which="full"):
    name = suffix(k, n, which)
    doc = rec.read(ROOT / (name + ".json"))
    file = ROOT / (name + ".npz")
    if doc["amplitudes"] != sha(file) or doc["code"] != sha(__file__):
        raise ValueError("Stale detector")
    with np.load(file, allow_pickle=False) as data:
        return doc, dict(data)


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        which, k, n = arg.split("-")
        study(k, int(n), which)
