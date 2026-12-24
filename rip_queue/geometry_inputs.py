"""Interventions on the three input factors in one diagnostic sector."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from itertools import combinations
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from . import geometry_sector as sector
from .data import save, sha
from .g_return import jsonable

gd = sector.gd
KEYS = ("energy", "start", "outgoing")


def groups():
    return [t for k in range(4) for t in combinations(KEYS, k)]


def replace(point, other, keys):
    return {**point, **{k: other[k] for k in keys}}


def spectrum(w, j, args):
    """Singular values of the loaded return matrix for rule 59516, triplet."""
    if sector.rule(args) != 59516:
        raise ValueError("This diagnostic requires the directional triplet return")
    shape = gd.gp.rp.SHAPES[args[0]]
    p, direction = gd.gp.rp.channels(w, j)
    power = abs(w["outgoing"][1] @ gd.ds.es.port(shape, j)) ** 2
    u = direction * np.sqrt(power / power.sum())
    r = 1 / (1 + args[2] * power / 8)
    d = np.exp(1j * shape.radius * np.pi * (1 + args[-1]) * p)
    a = (
        np.eye(len(d))
        + r[:, None] * d[:, None] * (np.eye(len(d)) - 2 * np.outer(u, u)) * d[None, :]
    )
    left, s, v = np.linalg.svd(a)
    k = abs(v[-1]).argmax()
    return dict(
        smallest=s[-1],
        next=s[-2],
        largest=s[0],
        label=w["labels"][k],
        share=abs(v[-1, k]) ** 2,
    )


def study(folder, holdout, swaps, out):
    info = json.loads(swaps.read_bytes())
    r = json.loads(holdout.read_bytes())
    result = dict(code=sha(__file__), swaps=sha(swaps), holdout=sha(holdout), tests={})
    for key, t in info["tests"].items():
        n = int(key)
        j = int(t["largest"])
        args = t["spec"]
        waves = []
        for e in (54.3944, 54.3943):
            old = r["points"][f"{n}-{e}"]
            for k, digest in old["inputs"].items():
                if sha(gd.expected(folder, n, e, int(k))) != digest:
                    raise ValueError("Changed sector")
            packets = gd.fa.pool.pb.packets(folder, folder, n, e, range(1, 17))
            waves.append(packets[j])
        for k in ("labels", "orbitals", "visible"):
            np.testing.assert_array_equal(waves[0][k], waves[1][k])
        raw = gd.assemble(folder, n, e, packets)
        original = SimpleNamespace(
            det=gd.gp.fm.rb.ks.law.inv.beam(
                gd.gp.fm.rb.ks.law.donors.INPUT, str(n), 16
            ).det
        )
        det = gd.fa.Direct(n, e, packets, original, raw)
        z, release, err = gd.fa.scatter(packets, *args)
        base = det.counts(z, release)
        full = np.array(old["results"]["extent"]["counts"])
        tests = {}
        for keys in groups():
            w = replace(waves[1], waves[0], keys)
            v, _, defect = gd.fa.scatter({j: w}, *args)
            y = full + t["weight"] * (det.counts({**z, j: v[j]}, release) - base)
            p = gd.fa.ra.da.ea.read(gd.fa.fs.km.ROWS, y)
            label = "+".join(keys) or "unchanged"
            tests[label] = dict(
                ratios=[p["prediction"][i] for i in sector.drift.angles()],
                passes=p["priority"]["passes"],
                defect=defect,
                spectrum=spectrum(w, j, args),
            )
            print(
                n,
                label,
                tests[label]["passes"],
                tests[label]["ratios"][1],
                tests[label]["spectrum"]["smallest"],
            )
        np.testing.assert_allclose(
            t["swaps"][str(j)]["ratios"],
            tests["+".join(KEYS)]["ratios"],
            atol=2e-10,
            rtol=0.0,
        )
        result["tests"][key] = tests
    save(out, jsonable(result))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "holdout", "swaps", "out"):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
