"""Bounds independent of a particular refit on the original stationary panel."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import g_scale as g
from .data import save, sha
from .g_return import jsonable

ROOT, cb, b = g.ROOT, g.cb, g.big.b


def difference(first, last):
    if not np.all((first[:, 1] == 1) & (last[:, 1] == 1)):
        raise ValueError("Non-unit denominator")
    return np.column_stack(
        [np.nextafter(first[:, 0] - last[:, 0], -np.inf), first[:, 1]]
    )


def study():
    arch = cb.tx.Archive()
    data, l, a, s, _, _, docs = cb.assemble(arch)
    tags = ["A", "H", "A4", "H4"]
    g.tab.inputs(data, tags)
    files = {tag: sha(ROOT / f"atom-{tag}.json") for tag in tags}
    drop = np.char.find(l, "/105:") >= 0
    assert drop.sum() == 44
    a[drop] = 1.0
    seed = set(arch.index) | {i for i, w in g.tab.rec.frozen()[g.tab.rec.COMMON]["mix"]}
    out = dict(
        code=sha(__file__),
        docs=docs,
        files=files,
        controls=1696,
        protocol=sha(ROOT / "effect.md"),
        tests={},
    )
    path = ROOT / "effect.json"

    def solve(name, y, sign, first=None, last=None):
        t = b.pb.optimum(l, a, s, y, sign, sorted(seed))
        if any("/105:" in k for k, w in t["dual"]):
            raise ArithmeticError("Unexpected calibration")
        t["bound"] = v = b.pb.ceiling(data, t["dual"], y, sign)
        if abs(t["estimate"] - v) > 1.0e-7:
            raise ArithmeticError("Inconclusive price")
        if first:
            limit = (np.floor if sign == -1 else np.ceil)(v * 1.0e8) / 1.0e8
            t["integer"] = b.ci.verify(
                data, t["dual"], first, 105, limit, sign == -1, last
            )
        seed.update(i for i, w in t["trial"])
        out["tests"][name] = t
        print(name, v, t["estimate"], flush=True)
        save(path, jsonable(out))

    for tag in "AH":
        old = "atom-" + tag
        new = old + "4"
        for x, y in [(new, old), (old, new)]:
            obj = difference(data[x][0][:, 105], data[y][0][:, 105])
            solve(x + "/" + y, obj, -1, x, y)
        for sign in (-1, 1):
            solve(new + "/" + str(sign), data[new][0][:, 105], sign, new)
    for tag in ["atom-H", "atom-H4"]:
        y = data[tag][1][:, 17]
        solve(tag + "/3s", np.column_stack([y, np.ones_like(y)]), -1)


if __name__ == "__main__":
    study()
