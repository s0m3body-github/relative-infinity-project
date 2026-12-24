"""Reprice the third-shell endpoints of the no-g certificate, one subset at a time."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from itertools import combinations
import numpy as np
from . import g_scale as g
from .data import save, sha
from .g_return import jsonable

ROOT = g.ROOT
ROWS = {
    "S": "atom-H/n3/17:upper",
    "D": "36/n3/19:upper",
    "P20": "34/n3/8:upper",
    "P30": "34/n3/10:upper",
}


def subsets():
    for n in range(1, len(ROWS) + 1):
        yield from combinations(ROWS, n)


def study():
    arch = g.cb.tx.Archive()
    data, l, a, b, meta = g.setup("base", arch)
    source = ROOT / "scale-base.json"
    old = g.tab.rec.read(source)["tests"]["1718/absent/all"]["minimum"]
    keep = np.isin(l, [k for k, w in old["dual"]])
    ll, x, s = l[keep], a[keep], b[keep]
    del a
    assert len(ll) == 52 and set(ll[s != 0]) == set(ROWS.values())
    assert all("/105:" not in k for k in ll)
    report = dict(
        code=sha(__file__),
        source=sha(source),
        protocol=sha(ROOT / "core.md"),
        rows=ROWS,
        conditions=ll,
        tests={},
        other={},
    )
    seed = set(arch.index) | {i for i, w in old["trial"]}
    source = ROOT / "blind-base.json"
    report["blind"] = sha(source)
    for name, r in g.tab.rec.read(source)["tests"].items():
        report["other"][name] = {
            k: g.tab.p.third.score(sum(w * data[k][1][i] for i, w in r["trial"]), 1.0)
            for k in ("atom-A", "atom-H", "34", "36")
        }
        seed.update(i for i, w in r["trial"])
    for names in subsets():
        use = (s == 0) | np.isin(ll, [ROWS[k] for k in names])
        t = g.minimum(data, ll[use], x[use], s[use], sorted(seed))
        seed.update(i for i, w in t["trial"])
        report["tests"]["/".join(names)] = t
        print(names, t["lower"], t["estimate"], flush=True)
        save(ROOT / "core.json", jsonable(report))


if __name__ == "__main__":
    study()
