"""Profile the stationary 34-p2 integral with and without absolute angular data."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import causal_bounds as cb, packet_bound as pb
from .data import save, sha
from .g_return import jsonable

ROOT = cb.ROOT


def absolute(label):
    src, *ix = label.split(":")[0].split("/")
    if len(ix) != 1 or src == "spin" or src in cb.tj.tc.pc.KEYS:
        return False
    channel = pb.scan.h.km.ROWS[int(ix[0])]["channel"]
    return channel in ("excitation", "two_s", "two_p", "integral")


def study():
    archive = cb.tx.Archive()
    data, labels, a, b, _, names, docs = cb.assemble(archive)
    prior = ROOT / "integral.json"
    seed = [i for i, w in cb.off.snap.read(prior)["tests"]["full/0.0/1718"]["trial"]]
    report = dict(code=sha(__file__), docs=docs, prior=sha(prior), tests={})
    y = data["34-p2"][0][:, 105]
    if not np.all(y[:, 1] == 1.0):
        raise ArithmeticError("Non-unit denominator")
    absolute_rows = np.array([absolute(k) for k in labels])
    integral = np.char.find(labels, "/105:") >= 0
    assert np.all(absolute_rows[integral])
    for n, panels in [(1718, 22), (950, 10), (694, 6)]:
        for tag, drop, num in [
            ("original", integral, 1),
            ("relative", absolute_rows, 24),
        ]:
            # Folds precede the lower-energy and spin controls in the matrix.
            used = np.arange(len(labels)) < 2 * max(n, 950)
            if n == 694:
                used &= ~np.isin([k.split("/")[0] for k in labels], cb.tj.FOLDS)
            use = used & ~drop
            assert use.sum() == 2 * (n - num * panels)
            x = a[use]
            for sign in [1, -1]:
                key = f"{n}/{tag}/{sign}"
                t = pb.optimum(labels[use], x, b[use], y, sign, seed)
                t["bound"] = pb.ceiling(data, t["dual"], y, sign)
                if abs(t["bound"] - t["estimate"]) > 1.0e-7:
                    raise ArithmeticError("Inconclusive price")
                t["kept"] = int(use.sum() // 2)
                seed = sorted(set(seed) | {i for i, w in t["trial"]})
                t["central"] = {
                    k: sum(data[k][0][i, 105, 0] * w for i, w in t["trial"])
                    for k in cb.p.NAMES
                }
                report["tests"][key] = t
                print(key, t["kept"], t["bound"], t["estimate"], t["scale"], flush=True)
                save(ROOT / "calibration.json", jsonable(report))
            del x


if __name__ == "__main__":
    study()
