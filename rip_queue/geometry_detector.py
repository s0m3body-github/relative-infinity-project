"""Reconstruct the archived detector at each freshly computed energy, through J = 112."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from . import geometry_beam as gb
from . import geometry_paths as gp
from . import flight_audit as fa
from .data import save, sha
from .g_return import jsonable

reduce = gp.fm.rb.ks.ab.orbital_shape.reduce
ds = gp.ds


def expected(folder, n, e, j):
    if 1 <= j <= 16:
        return folder / gb.approach.name(n, e, j)
    return folder / f"n{n}-r40" / f"{e}-{j}.json"


def assemble(folder, n, e, packets):
    """Use the complete open column from each packet where it was computed directly."""
    cfg = gb.approach.solve.configuration(n, 40, folder)
    direct = reduce.born.calculate(n, folder, e, config=cfg)
    data = dict(visible=gb.approach.generate.LOW, partials={str(float(e)): {}})
    blocks = {}
    for j in range(113):
        if j in packets:
            w = packets[j]
            if (
                tuple(int(w[k]) for k in ("n", "j")) != (n, j)
                or float(w["energy"]) != e
            ):
                raise ValueError("Mislabeled direct wave")
            np.testing.assert_array_equal(w["visible"], data["visible"])
            start = w["start"]
            labels = w["labels"]
            if (
                max(float(w[k]) for k in ("base_defect", "symmetry", "loaded_defect"))
                > 1e-7
            ):
                raise ValueError("Unbalanced direct sector")
            bound = 1e-7
        else:
            t = json.loads(expected(folder, n, e, j).read_bytes())
            if (t["energy"], t["J"]) != (e, j) or not 0 <= t["defect"] <= 2e-6:
                raise ValueError("Mislabeled or unbalanced high wave")
            labels = [row[:2] for row in t["open"]]
            start = np.array([[complex(*c) for c in row[2:4]] for row in t["open"]]).T
            bound = 2e-6
        if not np.max(abs((abs(start) ** 2).sum(axis=1) - 1)) <= bound:
            raise ArithmeticError("Unbalanced open exits")
        lookup = {tuple(row): k for k, row in enumerate(labels)}
        ground = start[:, lookup[0, j]]
        data["partials"][str(float(e))][str(j)] = dict(
            open=[[0, j, *map(gb.capture.pair, ground)]]
        )
        blocks[j] = [(a, l, start[:, lookup[a, l]], b) for a, l, b in direct["born"][j]]
    return reduce.low_columns(data, direct, cfg, blocks)


def detector(folder, packet_dir, source, n, e):
    packets = gp.fm.rb.ks.pool.pb.packets(packet_dir, packet_dir, n, e, range(1, 17))
    hashes = {
        str(j): sha(expected(packet_dir if 1 <= j <= 16 else folder, n, e, j))
        for j in range(113)
    }
    raw = assemble(folder, n, e, packets)
    original = SimpleNamespace(
        det=gp.fm.rb.ks.law.inv.beam(gp.fm.rb.ks.law.donors.INPUT, str(n), 16).det
    )
    d = fa.Direct(n, e, packets, original, raw)
    record = json.loads(gp.ROOT.read_bytes())["coherent"]["all"]
    net = {}
    for index, w in record["weights"]:
        for k, t, x, mass in fa.records(index):
            if t:
                raise ValueError("Time variation in coherent replay")
            key = (k, x)
            net[key] = net.get(key, 0.0) + w * mass
    result = {}
    defect = 0.0
    count = np.zeros((106, 2))
    rates = {}
    for (k, x), w in net.items():
        i, law = divmod(k, 192)
        path = source / f"{i:03d}.npz"
        rates[path.name] = sha(path)
        with np.load(path, allow_pickle=False) as rec:
            rate = rec["rate"][law]
        a, r, err = fa.scatter(packets, i, law, rate, 0.0, x)
        defect = max(defect, err)
        z = d.counts(a, r)
        count += w * z
        if k == 39072 and x == -1 / 256:
            result["short"] = dict(weight=w, counts=z)
    a, r, err = fa.scatter(packets, 0, 0, 0.0, 0.0, 0.0)
    result["bare"] = d.counts(a, r)
    result["frozen"] = fa.ra.da.ea.read(fa.fs.km.ROWS, count)
    return dict(
        code=sha(__file__),
        original=sha(gp.ROOT),
        n=n,
        energy=e,
        inputs=hashes,
        rates=rates,
        defect=max(defect, err),
        integral=d.spread,
        **result,
    )


def study(folder, packet_dir, source, n, out, energies):
    out.mkdir(exist_ok=True, parents=True)
    for e in energies or gb.ENERGIES:
        path = out / f"{n}-{e}.json"
        if path.exists():
            t = json.loads(path.read_bytes())
            if (
                t["code"] != sha(__file__)
                or t["original"] != sha(gp.ROOT)
                or (t["n"], t["energy"]) != (n, e)
            ):
                raise ValueError("Stale detector output")
            continue
        if all(
            expected(packet_dir if 1 <= j <= 16 else folder, n, e, j).exists()
            for j in range(113)
        ):
            z = detector(folder, packet_dir, source, n, e)
            save(path, jsonable(z))
            print(n, e, z["frozen"]["priority"]["passes"], z["defect"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "packet_dir", "source"):
        parser.add_argument(k, type=Path)
    parser.add_argument("n", type=int)
    parser.add_argument("out", type=Path)
    parser.add_argument("energies", type=float, nargs="*")
    study(**vars(parser.parse_args()))
