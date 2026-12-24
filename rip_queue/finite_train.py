"""One fixed 100 eV training protocol for the four finite-source libraries."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
from pathlib import Path
import numpy as np
from . import finite_source as fs, two_train as tr
from .data import save, sha
from .g_return import jsonable

ROOT = Path("build/finite-source")
st = fs.st
OPTIONS = [(k, w) for w in fs.WIDTHS for k in ("two", "supply")]


def folder(kind, width):
    return ROOT / (kind + "-" + width)


def identity(kind, width):
    return jsonable(
        dict(
            kind=kind,
            width=fs.WIDTHS[width],
            code=sha(__file__),
            law=sha(fs.__file__),
            old=tr.calibration_identity(),
            laws=fs.laws(kind),
            packet=sha(st.donor.__file__),
            kernel=sha(st.pc.SOURCE),
        )
    )


def parts(kind):
    n, step = (len(fs.ts.PAIRS), 24) if kind == "two" else (len(fs.es.SHAPES), 8)
    for i in range(0, n, step):
        yield range(i, min(i + step, n))


def specs(kind, width, collapse=True):
    path = folder(kind, width) / "train"
    config = identity(kind, width)
    data = []
    for ids in parts(kind):
        t = json.loads((path / f"{ids.start:04d}.json").read_bytes())
        if config != t["config"]:
            raise ValueError("Different inputs")
        data.extend(t["spec"])
    v = np.array(data)
    np.testing.assert_array_equal(
        v[:, 0] * len(fs.laws(kind)) + v[:, 1], np.arange(len(v))
    )
    if not collapse:
        return v
    use = v[:, 2] > 0
    use[np.flatnonzero(~use)[0]] = True
    return v[use]


def supply(d, bank, ids, grid, rows):
    n = len(fs.pr.LAWS)
    read = st.Readout(bank, d)
    shapes = np.repeat(np.arange(len(ids)), n)
    laws = np.tile(np.arange(n), len(ids))

    def score(y):
        return ((2 * st.p.ds.et.signed(rows, read.excitation(y))) ** 2).mean(axis=1)

    scores = np.empty((len(laws), len(grid)))
    for k in range(0, len(grid), 16):
        g = grid[k : k + 16]
        y = bank.change(
            np.repeat(shapes[::3], len(g)),
            np.repeat(laws[::3], len(g)),
            np.tile(g, len(laws) // 3),
            read.keep,
        )
        for spin in range(3):
            scores[spin::3, k : k + len(g)] = score(
                y * fs.pr.SPIN[spin, :, None]
            ).reshape(-1, len(g))

    def loss(rate):
        return score(bank.change(shapes, laws, rate, read.keep))

    rate, rms = tr.optimize(loss, grid, scores)
    return np.column_stack((np.array(ids)[shapes], laws, rate, rms))


def train(kind, width, d):
    config = identity(kind, width)
    path = folder(kind, width) / "train"
    path.mkdir(parents=True, exist_ok=True)
    rows = config["old"]["rows"]
    grid = st.p.ds.et.GRID
    method = tr.train if kind == "two" else supply
    for ids in parts(kind):
        file = path / f"{ids.start:04d}.json"
        if file.exists():
            if json.loads(file.read_bytes())["config"] != config:
                raise ValueError("Different inputs")
            continue
        bank = fs.bank(kind, fs.WIDTHS[width])(d.packets, ids)
        rec = method(d, bank, ids, grid, rows)
        save(file, jsonable(dict(config=config, spec=rec)))
        print(kind, width, ids.start, rec[:, 3].min(), flush=True)
    print("stored", kind, width, len(specs(kind, width)), flush=True)


if __name__ == "__main__":
    import sys

    d = st.detector(st.p.ds.sw.Model(st.h.LIVE), "34-100")
    for kind, width in OPTIONS:
        if len(sys.argv) == 1 or folder(kind, width).name in sys.argv[1:]:
            train(kind, width, d)
