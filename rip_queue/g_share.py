"""Profile the J=4 through 9 part of the 3s total over all stationary candidates."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import g_terms as terms, g_scale as g, g_blind as blind
from .data import save, sha
from .g_return import jsonable

tab, p, ROOT = g.tab, g.tab.p, g.ROOT


class Middle:
    def __init__(self, atom):
        old, ref, jobs, tail = terms.modes(atom)
        self.channels = []
        self.index = []
        offset = 0
        for j, t in atom.d.packets.items():
            idx, weight = jobs[j]
            if 4 <= j <= 9:
                self.index.append(offset + idx - 1)
                self.channels.append((j, idx, weight))
            offset += len(t["labels"]) - 1
        self.old = np.stack([old[j] for j, i, w in self.channels], axis=1)
        self.weight = np.stack([w for j, i, w in self.channels], axis=1)

    def __call__(self, z):
        return (abs(z[:, :, self.index] + self.old) ** 2 * self.weight).sum(axis=(1, 2))

    def event(self, z, r):
        return sum(
            (
                w
                * ((abs(z[j][:, :, i] + self.old[:, k]) ** 2).mean(axis=0) + r[j][:, i])
            ).sum()
            for k, (j, i, w) in enumerate(self.channels)
        )


def values():
    atom = p.rec.assemble("H", "base")
    d = atom.d
    read = Middle(atom)
    cat = tab.off.fr.catalog()

    def one(i):
        return read.event(*tab.off.fr.scatter(d.packets, cat[i]))

    v = np.concatenate(
        [np.array([one(i) for i in range(159)])]
        + [
            y
            for args in tab.off.batches(cat)
            for _, y, err in tab.batch(d, read, *args)
        ]
    )
    cases = p.rec.frozen() | terms.seventh.frozen()
    ids = sorted({i for c in cases.values() for i, m in c["mix"]})
    diff = max(abs(v[i] - one(i)) for i in ids)
    checked = p.rec.read(ROOT / "terms-base-H.json")["tests"]
    for name, c in cases.items():
        if float(name.split("/")[1]):
            continue
        y = np.array(checked[name]["j"])[4:10].sum()
        diff = max(diff, abs(y - sum(m * v[i] for i, m in c["mix"])))
    if len(v) != 182069 or diff > 1.0e-10:
        raise ArithmeticError("Inconsistent library")
    np.save(ROOT / "share.npy", v)
    return v, diff


def study():
    v, err = values()
    arch = g.cb.tx.Archive()
    data, l, a, b, meta = g.setup("base", arch)
    y = np.column_stack([v, data["atom-H"][1][:, 17]])
    if np.min(v) < 0 or not np.all(y[:, 1] > v):
        raise ValueError("Invalid 3s share")
    old = p.rec.read(ROOT / "scale-base.json")["tests"]["1718/absent/all"]
    seed = set(arch.index) | {i for t in (old, old["minimum"]) for i, w in t["trial"]}
    out = dict(
        code=sha(__file__),
        source=sha(ROOT / "share.npy"),
        error=err,
        protocol=sha(ROOT / "share.md"),
        tests={},
    )
    for n in (1862, 1696, 1656):
        use = g.pick(l, 1718, "absent", "all")
        if n < 1862:
            use[2 * 1718 :] = False
        if n == 1656:
            use &= blind.keep(l, 1718)
        assert use.sum() == 2 * n
        r = g.big.b.pb.optimum(l[use], a[use], b[use], y, -1, sorted(seed))
        r["lower"] = g.big.b.pb.ceiling(data, r["dual"], y, -1)
        if abs(r["lower"] - r["estimate"]) > 1.0e-7:
            raise ArithmeticError("Unverified bound")
        seed.update(i for i, w in r["trial"])
        out["tests"][str(n)] = r
        print(n, r["lower"], r["estimate"], flush=True)
        save(ROOT / "share.json", jsonable(out))


if __name__ == "__main__":
    study()
