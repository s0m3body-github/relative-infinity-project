"""Fit the single strength on the archived 34-orbital 100 eV training set."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from pathlib import Path
import json
import numpy as np
from . import packet_study as st, two_source as ts
from .data import save, sha
from .g_return import jsonable

ROOT = Path("build/two-source")
N = len(ts.LAWS)
CHUNK = 24


def calibration_identity():
    return jsonable(
        dict(
            model=sha(ts.__file__),
            training=sha(__file__),
            detector=sha(st.__file__),
            ports=sha(ts.es.__file__),
            laws=ts.LAWS,
            grid=st.p.ds.et.GRID,
            rows=st.p.ds.rows()["100"][:25],
            pairs=len(ts.PAIRS),
        )
    )


def optimize(loss, grid, scores):
    k = scores.argmin(axis=1)
    rate = grid[k]
    best = scores.min(axis=1)
    lo, hi = grid[np.maximum(k - 1, 0)], grid[np.minimum(k + 1, len(grid) - 1)]
    for _ in range(12):
        u, v = (lo + rate) / 2, (rate + hi) / 2
        su, sv = loss(u), loss(v)
        l = (su < best) & (su <= sv)
        r = (sv < best) & (sv < su)
        lo, hi = np.where(l, lo, np.where(r, rate, u)), np.where(
            r, hi, np.where(l, rate, v)
        )
        rate = np.where(l, u, np.where(r, v, rate))
        best = np.minimum(best, np.minimum(su, sv))
    np.testing.assert_allclose(loss(rate), best, atol=1.0e-10, rtol=0.0)
    return rate, np.sqrt(best)


def train(d, bank, ids, grid, rows):
    read = st.Readout(bank, d)
    pair = np.repeat(np.arange(len(ids)), N)
    law = np.tile(np.arange(N), len(ids))

    def score(v):
        return ((2 * st.p.ds.et.signed(rows, read.excitation(v))) ** 2).mean(axis=1)

    scores = np.empty((len(law), len(grid)))
    for k in range(0, len(grid), 8):
        g = grid[k : k + 8]
        y = bank.change(
            np.repeat(pair[::3], len(g)),
            np.repeat(law[::3], len(g)),
            np.tile(g, len(law) // 3),
            read.keep,
        )
        for spin in range(3):
            scores[spin::3, k : k + len(g)] = score(
                y * st.pr.SPIN[spin, :, None]
            ).reshape(-1, len(g))

    def loss(rate):
        return score(bank.change(pair, law, rate, read.keep))

    rate, rms = optimize(loss, grid, scores)
    return np.column_stack((np.array(ids)[pair], law, rate, rms))


def specs(root=ROOT):
    identity = calibration_identity()
    parts = []
    for i in range(0, len(ts.PAIRS), CHUNK):
        rec = json.loads((root / "train" / f"{i:04d}.json").read_bytes())
        if rec["identity"] != identity:
            raise ValueError("Inputs changed")
        parts.extend(rec["spec"])
    t = np.array(parts)
    np.testing.assert_array_equal(t[:, 0] * N + t[:, 1], np.arange(len(ts.PAIRS) * N))
    active = t[:, 2] > 0
    active[np.flatnonzero(~active)[0]] = True
    return t[active]


def study(root=ROOT):
    d = st.detector(st.p.ds.sw.Model(st.h.LIVE), "34-100")
    identity = calibration_identity()
    rows = identity["rows"]
    if len(rows) != 25 or any(
        r["channel"] != "excitation" or r["bars"] != 2 for r in rows
    ):
        raise ValueError("Changed calibration")
    (root / "train").mkdir(exist_ok=True, parents=True)
    for i in range(0, len(ts.PAIRS), CHUNK):
        out = root / "train" / f"{i:04d}.json"
        if out.exists():
            if json.loads(out.read_bytes())["identity"] != identity:
                raise ValueError("Obsolete calibration")
            continue
        ids = range(i, min(i + CHUNK, len(ts.PAIRS)))
        bank = ts.Bank(d.packets, ids)
        rec = train(d, bank, ids, st.p.ds.et.GRID, rows)
        save(out, jsonable(dict(identity=identity, spec=rec)))
        print(i, rec[:, 3].min(), sum(rec[:, 2] > 0), flush=True)
    print("stored", len(specs(root)))


if __name__ == "__main__":
    study()
