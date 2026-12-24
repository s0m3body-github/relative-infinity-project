"""Stationary second- and third-shell responses on matched targets."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import sys
import numpy as np
from . import g_forecast as p, causal_offsets as off
from .data import save, sha
from .g_return import jsonable

ROOT, rec = p.ROOT, p.rec


def key(k, which):
    if k not in ("A", "H") or which not in ("base", "full"):
        raise ValueError("Not a complete target")
    return "atom-" + k + ("4" if which == "full" else "")


def batch(d, td, group, spec, factory):
    ids, law = spec[:, :2].astype(int).T
    shapes, index = np.unique(ids, return_inverse=True)
    if factory is None:
        factory = off.st.donor.Coupled if group == "supply" else off.st.Bank
    bank = factory(d.packets, shapes)
    rd = off.st.Readout(bank, d)
    assert d.e != 100
    for start in range(0, len(ids), 256):
        sl = slice(start, start + 256)
        z = bank.change(index[sl], law[sl], spec[sl, 2])
        err = np.add.reduceat(
            abs(bank.b + z) ** 2 - abs(bank.b) ** 2, bank.offsets[:-1], axis=2
        )
        if group != "packet":
            err += abs(bank.initial + bank.ground) ** 2 - abs(bank.initial) ** 2
        yield rd.counts(z[:, :, rd.keep]), td(z), np.max(abs(err))


def library(k, which):
    name = key(k, which)
    source = ROOT / f"{which}-{k}.json"
    prior = rec.read(source)
    atom = rec.assemble(k, which)
    if prior["inputs"] != json.loads(json.dumps(jsonable(atom.inputs))):
        raise ValueError("Detector inputs have changed")
    d = atom.d
    td = p.third.Third(atom)
    cat = off.fr.catalog()
    y, h = np.empty((len(cat), 106, 2)), np.empty((len(cat), 20))

    def direct(i):
        z, rel = off.fr.scatter(d.packets, cat[i])
        return d.counts(z, rel), td.event(z, rel)

    for i in range(159):
        y[i], h[i] = direct(i)
    offset = 159
    balance = 0.0
    for args in off.batches(cat):
        for v, w, err in batch(d, td, *args):
            sl = slice(offset, offset + len(v))
            y[sl], h[sl] = v, w
            balance = max(balance, err)
            offset += len(v)
    if offset != len(cat) or offset != 182069 or balance > 1e-8:
        raise ArithmeticError((offset, balance))
    if (
        not np.isfinite(y).all()
        or not np.isfinite(h).all()
        or np.min(y[:, :, 1]) <= 0
        or h.min() < 0
    ):
        raise ValueError("Invalid counts")
    cases = rec.frozen()
    ids = sorted({i for c in cases.values() for i, m in c["mix"]})
    errors = []
    for i in ids:
        v, w = direct(i)
        errors.append([np.max(abs(y[i] - v)), np.max(abs(h[i] - w))])
    for label, t in cases.items():
        if float(label.split("/")[1]):
            continue
        old = prior["tests"][label]
        v, w = (sum(m * r[i] for i, m in t["mix"]) for r in (y, h))
        errors.append(
            [
                np.max(abs(v - old["counts"])),
                np.max(abs(w - old["third"]["prediction"])),
            ]
        )
    if np.max(errors) > 1.0e-9:
        raise ArithmeticError(np.max(errors, axis=0))
    digests = []
    for suffix, r in zip(("", "-3"), (y, h), strict=True):
        file = ROOT / (name + suffix + ".npy")
        np.save(file, r)
        digests.append(sha(file))
    info = dict(
        code=sha(__file__),
        source=sha(source),
        data=digests,
        checked=len(ids),
        balance=balance,
        error=np.max(errors, axis=0),
    )
    save(ROOT / (name + ".json"), jsonable(info))
    print(name, info, flush=True)


def inputs(data, tags):
    for tag in tags:
        name = key(tag[0], "base" if len(tag) == 1 else "full")
        if name != "atom-" + tag or name in data:
            raise ValueError(tag)
        meta = rec.read(ROOT / (name + ".json"))
        files = [ROOT / (name + suffix + ".npy") for suffix in ("", "-3")]
        if [sha(f) for f in files] != meta["data"] or meta["code"] != sha(__file__):
            raise ValueError("Library has changed")
        data[name] = tuple(np.load(f, mmap_mode="r") for f in files)


if __name__ == "__main__":
    for k in sys.argv[2:] or ("A", "H"):
        library(k, sys.argv[1])
