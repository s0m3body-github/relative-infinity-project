"""Upper limit on the central integral with all other integrated Q cuts omitted."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import causal_bounds as cb, packet_bound as pb
from .data import save, sha
from .g_return import jsonable

ROOT = cb.ROOT


def study():
    arch = cb.tx.Archive()
    data, labels, a, b, ranges, names, docs = cb.assemble(arch)
    out = dict(
        code=sha(__file__), docs=docs, source=sha(ROOT / "bounds.json"), tests={}
    )
    prior = cb.off.snap.read(ROOT / "bounds.json")["tests"]
    no_q = np.char.find(labels, "/105:") < 0
    a[~no_q] = 1.0
    ix = [arch.index.index(i) for i in arch.point]
    for group, step in [
        ("full", 0),
        ("pulse", 1),
        ("pulse", 2),
        ("pulse", 3),
        ("finite", 0),
    ]:
        width = cb.p.WIDTHS[step]
        mask = cb.allowed(ranges, arch, group)
        tag = f"{group}/{width}"
        ids = [i for i, w in prior[f"{tag}/merged/1718"]["trial"]]
        y = data["34-p2"][0][:, 105].copy()
        if step:
            small, l, x, s = cb.search.system(arch.panel(step), names)
            np.testing.assert_array_equal(labels, l)
            x[~no_q] = 1.0
            a[:, arch.point] = x[:, ix]
            y[arch.point] = small["34-p2"][0][ix, 105]
        if not np.all(y[:, 1] == 1.0):
            raise ValueError("Expected unit denominator")
        for count in (1334, 1718):
            # Other families are priced at a prohibitive negative objective.
            obj = y.copy()
            obj[~mask, 0] = -1.0e8
            t = pb.optimum(
                labels[: 2 * count], a[: 2 * count], b[: 2 * count], obj, 1, ids
            )
            if any(not mask[i] for i, w in t["trial"]) or any(
                "/105:" in k for k, w in t["dual"]
            ):
                raise ArithmeticError("Unexpected trial or Q constraint")
            ids = sorted(set(ids) | {i for i, w in t["trial"]})
            v, c = pb.cert.margins(data, t["dual"], True)
            if step:
                u, d = pb.cert.margins(small, t["dual"], True)
                if c != d:
                    raise ArithmeticError("Changed scale")
                v[arch.point] = u[ix]
            up = pb.cert.up
            offset = up(float(c * (pb.Fraction(5, 4) if c >= 0 else pb.Fraction(3, 4))))
            t["bound"] = max(up(up(y[:, 0] + v) + offset)[mask])
            if abs(t["bound"] - t["estimate"]) > 1.0e-7:
                raise ArithmeticError("Unverified optimum")
            key = tag + "/" + str(count)
            out["tests"][key] = t
            print(key, t["estimate"], t["bound"], len(t["dual"]), flush=True)
            save(ROOT / "integral.json", jsonable(out))


if __name__ == "__main__":
    study()
