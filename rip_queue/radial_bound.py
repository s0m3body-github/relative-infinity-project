"""One-sided certificate for all event probabilities and all symmetric angular responses."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
import sys
import numpy as np
from . import radial_ring as ring, g_isolate as old, packet_bound as pb
from .data import save, sha
from .g_return import jsonable

g, exact, ROOT = old.g, old.g_integer, ring.ROOT
r = ring.r


def keep(labels, scope):
    return (np.char.find(labels, "/105:") < 0) & old.keep(
        labels, {"others": "H4-40", "absent": "H4"}[scope]
    )


def objective(coef, guard, kind):
    if kind == "free":
        m = coef.min(axis=1)
    elif kind == "point":
        m = coef[:, 0]
    else:
        raise ValueError(kind)
    return np.column_stack([np.nextafter(m - guard, -np.inf), np.ones(len(m))])


def certify(data, dual, y):
    # The fictitious endpoint is zero. Its upper-side margin is minus the
    # lower bound on each event's excess S-0.464P, with denominator one.
    extra = {"counter": (y[:, None, :], None, [dict(priority=True, upper=0.0)])}
    proof = exact.witness(data | extra, dual + [("counter/0:upper", 1.0)])
    return proof, float(np.nextafter(float(-Fraction(proof["maximum"])), -np.inf))


def study(k, n):
    r.verify("library")
    info = ROOT / f"ring-{k}{n}.json"
    m = r.rec.read(info)
    if (
        m["data"] != sha(info.with_suffix(".npy"))
        or m["code"] != sha(ring.__file__)
        or m["algebra"] != sha(ring.a.__file__)
    ):
        raise ValueError("Stale ring test")
    coef = np.load(info.with_suffix(".npy"), mmap_mode="r")
    arch = g.cb.tx.Archive()
    data, l, a, b, meta = g.setup("full", arch)
    t = r.rec.read(g.ROOT / "isolate.json")
    if meta["files"] != t["files"]:
        raise ValueError("Changed supervision")
    seed = set(arch.index) | {
        i for trial in [*t["tests"].values(), t["ratio"]] for i, w in trial["trial"]
    }
    path = ROOT / f"bound-{k}{n}.json"
    out = dict(
        code=sha(__file__),
        source=sha(info),
        protocol=sha(ROOT / "library.sha256"),
        tests={},
    )
    for scope in ("others", "absent"):
        mask = keep(l, scope)
        labels, x, s = l[mask], a[mask], b[mask]
        if scope == "others" and len(labels) != 4054:
            raise ArithmeticError(len(labels))
        for kind in ("free", "point"):
            y = objective(coef, m["guard"], kind)
            opt = pb.optimum(labels, x, s, y, -1, sorted(seed))
            seed.update(i for i, w in opt["trial"])
            proof, lo = certify(data, opt["dual"], y)
            if abs(lo - opt["estimate"]) > 1.0e-7:
                raise ArithmeticError("Inconclusive pricing")
            case = scope + "-" + kind
            out["tests"][case] = dict(
                count=len(labels) // 2,
                proof=proof,
                lower=lo,
                estimate=opt["estimate"],
                dual=opt["dual"],
            )
            print(k, n, case, len(labels) // 2, len(opt["dual"]), lo, flush=True)
            save(path, jsonable(out))


if __name__ == "__main__":
    for key in sys.argv[1:]:
        study(key[0], int(key[1:]))
