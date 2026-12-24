"""Recompute the stationary library with all angular columns needed for apertures."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys
import numpy as np
from . import radial_detector as r, g_table as tab
from .data import save, sha
from .g_return import jsonable

ROOT = r.ROOT


def keys(t):
    return [
        (i, j, a, l) for i, (j, a, l) in enumerate(t["labels"].tolist()) if 1 <= j <= 16
    ]


def valid(y):
    return np.isfinite(y).all() and np.min(y[:, :, 1]) > 0


def library(k, n):
    r.verify("library")
    doc, t = r.load(k, n)
    atom = r.assemble(k, n)
    d = atom.d
    td = r.p.third.Third(atom)
    cat = r.catalog()
    group = keys(t)
    keys2 = [
        (
            j,
            list(map(tuple, d.packets[j]["labels"])).index(
                (d.packets[j]["visible"][a], l)
            ),
        )
        for _, j, a, l in group
    ]

    def direct(i):
        z, rel = r.p.cs.fr.scatter(d.packets, cat[i])
        if not all(len(u) == 1 for u in z.values()):
            raise ValueError("Multiple times")
        return (
            d.counts(z, rel),
            td.event(z, rel),
            np.stack([z[j][0, :, ix] for j, ix in keys2], axis=1),
            np.stack([rel[j][:, ix] for j, ix in keys2], axis=1),
        )

    y = np.empty((len(cat), 106, 2))
    h = np.empty((len(cat), 20))
    changes = np.empty((len(cat), 2, len(group)), complex)
    inc = np.zeros((159, 2, len(group)))
    for i in range(len(inc)):
        y[i], h[i], changes[i], inc[i] = direct(i)
    at = len(inc)
    balance = 0.0
    for family, spec, factory in tab.off.batches(cat):
        ids, law = spec[:, :2].astype(int).T
        shapes, index = np.unique(ids, return_inverse=True)
        if factory is None:
            factory = (
                tab.off.st.donor.Coupled if family == "supply" else tab.off.st.Bank
            )
        bank = factory(d.packets, shapes)
        rd = tab.off.st.Readout(bank, d)
        keep = [bank.index(j, ix) for j, ix in keys2]
        np.testing.assert_array_equal(np.sort(keep), rd.keep)
        for start in range(0, len(ids), 256):
            section = slice(start, start + 256)
            z = bank.change(index[section], law[section], spec[section, 2])
            err = np.add.reduceat(
                abs(bank.b + z) ** 2 - abs(bank.b) ** 2, bank.offsets[:-1], axis=2
            )
            if family != "packet":
                err += abs(bank.initial + bank.ground) ** 2 - abs(bank.initial) ** 2
            balance = max(balance, np.max(abs(err)))
            sl = slice(at, at + len(z))
            y[sl] = rd.counts(z[:, :, rd.keep])
            h[sl] = td(z)
            changes[sl] = z[:, :, keep]
            at += len(z)
        print(k, n, family, at, balance, flush=True)
    if (
        at != len(cat)
        or at != 182069
        or balance > 1.0e-8
        or not valid(y)
        or min(h.flat) < 0
        or not np.isfinite(h).all()
    ):
        raise ValueError("Wrong detector")
    idx = t["ids"]
    test = doc["tests"][r.NAME]
    errors = dict(
        angular=np.max(
            abs(t["delta"][:, [i for i, *_ in group]].transpose(0, 2, 1) - changes[idx])
        ),
        counts=np.max(abs(np.einsum("i,ijk->jk", t["mass"], y[idx]) - test["counts"])),
        third=np.max(abs(t["mass"] @ h[idx] - test["third"]["prediction"])),
    )
    if n == 4:
        data = {}
        tab.inputs(data, [k + "4"])
        a, b = data["atom-" + k + "4"]
        errors.update(prior=np.max(abs(a - y)), prior_third=np.max(abs(b - h)))
    if max(errors.values()) >= 1.0e-9:
        raise ArithmeticError(errors)
    tag = f"library-{k}{n}"
    files = {}
    for suffix, data in [("counts", y), ("third", h), ("delta", changes), ("inc", inc)]:
        path = ROOT / f"{tag}-{suffix}.npy"
        np.save(path, data)
        files[suffix] = sha(path)
    out = dict(
        source=doc["amplitudes"],
        code=sha(__file__),
        freeze=sha(ROOT / "library.sha256"),
        errors=errors,
        files=files,
        balance=balance,
        release=np.max(inc),
    )
    save(ROOT / f"{tag}.json", jsonable(out))
    print(tag, errors, np.max(inc), flush=True)


def load(k, n, files):
    tag = f"library-{k}{n}"
    doc = r.rec.read(ROOT / f"{tag}.json")
    if doc["code"] != sha(__file__) or doc["source"] != r.load(k, n)[0]["amplitudes"]:
        raise ValueError("Library code or amplitudes changed")
    result = []
    for suffix in files:
        path = ROOT / f"{tag}-{suffix}.npy"
        if sha(path) != doc["files"][suffix]:
            raise ValueError("Table changed")
        result.append(np.load(path, mmap_mode="r"))
    return result


if __name__ == "__main__":
    for key in sys.argv[1:]:
        library(key[0], int(key[1:]))
