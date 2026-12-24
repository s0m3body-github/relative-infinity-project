"""Minimum f shift with the energy and absolute optical assumptions relaxed."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import bridge_expanded as big
from .data import save, sha
from .g_return import jsonable

cb, b, ROOT = big.cb, big.b, big.ROOT


def select(labels, n, relative):
    keep = np.arange(len(labels)) < 2 * max(n, 950)
    if n == 694:
        keep &= ~np.isin([k.split("/")[0] for k in labels], cb.tj.FOLDS)
    keep &= ~np.array(
        [big.cal.absolute(k) if relative else "/105:" in k for k in labels]
    )
    return keep


def study():
    arch = cb.tx.Archive()
    data, labels, a, scale, _, _, docs = cb.assemble(arch)
    files = big.inputs(data)
    prior = ROOT / "joint-LH.json"
    seed = sorted(
        set(arch.index) | {i for i, w in b.read(prior)["tests"]["1718/merged"]["trial"]}
    )
    out = dict(code=sha(__file__), docs=docs, prior=sha(prior), files=files, tests={})
    for n, rel in [(694, False), (950, False), (1718, True)]:
        use = select(labels, n, rel)
        assert use.sum() == 2 * big.keep(n, rel)
        mat = a[use]
        for first, last in [("target-L", "34-p2"), ("36-p2", "target-H")]:
            x, y = [data[k][0][:, 105] for k in (first, last)]
            assert np.all((x[:, 1] == 1) & (y[:, 1] == 1))
            obj = np.column_stack([np.nextafter(x[:, 0] - y[:, 0], -np.inf), x[:, 1]])
            t = b.pb.optimum(labels[use], mat, scale[use], obj, -1, seed)
            if any("/105:" in k or (rel and big.cal.absolute(k)) for k, w in t["dual"]):
                raise ArithmeticError("Unexpected calibration")
            t["lower"] = b.pb.ceiling(data, t["dual"], obj, -1)
            if abs(t["lower"] - t["estimate"]) > 1.0e-7:
                raise ArithmeticError("Inconclusive price")
            t["integer"] = b.ci.verify(
                data,
                t["dual"],
                first,
                105,
                np.floor(t["lower"] * 1.0e8) / 1.0e8,
                True,
                last,
            )
            seed = sorted(set(seed) | {i for i, w in t["trial"]})
            key = f"{n}/{first}/{last}"
            out["tests"][key] = t
            print(key, big.keep(n, rel), t["integer"]["floor"], flush=True)
            save(ROOT / "robust.json", jsonable(out))
        del mat


if __name__ == "__main__":
    study()
