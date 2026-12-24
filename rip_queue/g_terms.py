"""Split the third-shell S integral into direct, interference and other intensities."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys
import numpy as np
from . import g_seventh as seventh
from .data import save, sha
from .g_return import jsonable

p, ROOT = seventh.p, seventh.ROOT


def modes(atom):
    d = atom.direct
    proj = p.third.td.integrals.generate_projector(d, 320)
    (key,) = [k for k in d["targets"] if p.third.tag(d, k) == "3s"]
    tail = proj["born_totals"][key]
    old, jobs = {}, {}
    ref = np.zeros((113, 4, 2))
    for j, row in atom.blocks.items():
        weight = np.pi * (2 * j + 1) / d["ki"] ** 2
        for (a, l, x, f), (b, m, u, v) in zip(
            row, proj["projected"][str(j)], strict=True
        ):
            if (a, l) != (b, m):
                raise ValueError("Misaligned columns")
            if a != int(key):
                continue
            if l != j or j in old:
                raise ValueError("Wrong 3s sector")
            amp = old[j] = np.asarray(x) - 1j * f + complex(u, v)
            tail -= weight * abs(complex(u, v)) ** 2
            ref[j, 0] = weight * p.third.WEIGHT * abs(amp) ** 2
            if j in atom.d.packets:
                k = list(map(tuple, atom.d.packets[j]["labels"])).index((a, l))
                jobs[j] = k, weight * p.third.WEIGHT
    assert set(old) == set(range(113)) and set(jobs) == set(range(1, 17))
    return old, ref, jobs, tail


def study(k, which):
    atom = p.rec.assemble(k, which)
    old, ref, jobs, tail = modes(atom)
    cases = p.rec.frozen() | seventh.frozen()
    results = {}
    files = []
    for part in ("", "seventh-"):
        file = ROOT / f"{part}{which}-{k}.json"
        files.append(sha(file))
        results.update(p.rec.read(file)["tests"])
    cat = p.cs.fr.catalog()
    changes = {}
    for i, w in p.events(cases):
        z, r, _ = p.motion(atom.d, cat, i, w)
        terms = changes[i, w] = np.zeros_like(ref)
        for j, (idx, weight) in jobs.items():
            terms[j, 1:] = (
                weight * p.cs.expand(old[j], z[j][:, :, idx], r[j][:, idx])[1:]
            )
    out = dict(
        code=sha(__file__),
        sources=files,
        tail=tail,
        terms=["background", "interference", "scattered", "released"],
        tests={},
    )
    for name, t in cases.items():
        s = ref + sum(v * changes[i, p.width(name, i)] for i, v in t["mix"])
        y = s.sum() + tail
        err = abs(results[name]["third"]["prediction"][17] - y)
        if err > 1.0e-10:
            raise ArithmeticError("Different integrated yield")
        out["tests"][name] = dict(
            y=y, err=err, j=s, terms=s.sum(axis=(0, 2)), spin=s.sum(axis=(0, 1))
        )
    print(k, which, out["tests"][seventh.NAME]["terms"], flush=True)
    save(ROOT / f"terms-{which}-{k}.json", jsonable(out))


if __name__ == "__main__":
    for scope in sys.argv[1:]:
        for k in "AH":
            study(k, scope)
