"""Keep a fitted distribution fixed while recomputing the full angular detector."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from . import geometry_detector as gd
from . import geometry_transfer as gt
from .data import save, sha
from .g_return import jsonable


def combine(counts, weights):
    if min(w for _, w in weights) < 0 or abs(sum(w for _, w in weights) - 1) > 1e-10:
        raise ValueError("Invalid probabilities")
    y = sum(w * counts[k] for k, w in weights)
    if np.min(y[..., 1]) <= 0 or not np.isfinite(y).all():
        raise ValueError("Invalid detector denominator")
    return y


def point(folder, source, n, e, record):
    paths = {str(j): sha(gd.expected(folder, n, e, j)) for j in range(113)}
    packets = gd.fa.pool.pb.packets(folder, folder, n, e, range(1, 17))
    raw = gd.assemble(folder, n, e, packets)
    original = SimpleNamespace(
        det=gd.gp.fm.rb.ks.law.inv.beam(gd.gp.fm.rb.ks.law.donors.INPUT, str(n), 16).det
    )
    d = gd.fa.Direct(n, e, packets, original, raw)
    counts = {}
    rates = {}
    worst = 0.0
    results = {}
    for name, mix in record["mix"].items():
        for k, w in mix:
            if k in counts:
                continue
            args = record["specs"][k]
            i, law, rate, time, x = args
            path = source / f"{i:03d}.npz"
            rates[path.name] = sha(path)
            with np.load(path, allow_pickle=False) as rec:
                if rec["rate"][law] != rate:
                    raise ValueError("Strength changed")
            delta, release, err = gd.fa.scatter(packets, *args)
            worst = max(worst, err)
            counts[k] = d.counts(delta, release)
        results[name] = gd.fa.ra.da.ea.read(gt.fs.km.ROWS, combine(counts, mix))
    return dict(
        n=n,
        energy=e,
        inputs=paths,
        rates=rates,
        defect=worst,
        spread=d.spread,
        results=results,
    )


def study(folder, source, replay, out, energies):
    record = json.loads(replay.read_bytes())
    if record["code"] != sha(gt.__file__) or record["audit"] != sha(gd.fa.__file__):
        raise ValueError("Detector changed")
    info = dict(
        code=sha(__file__), detector=sha(gd.__file__), replay=sha(replay), points={}
    )
    for e in energies:
        for n in gd.gp.fm.BOTH:
            t = point(folder, source, n, e, record)
            info["points"][f"{n}-{e}"] = t
            for key, v in t["results"].items():
                print(
                    n,
                    e,
                    key,
                    v["priority"]["passes"],
                    v["prediction"][68],
                    v["prediction"][63],
                    flush=True,
                )
    save(out, jsonable(info))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "source", "replay", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("energies", type=float, nargs="+")
    study(**vars(p.parse_args()))
