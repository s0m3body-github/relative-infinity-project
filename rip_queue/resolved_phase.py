"""Hold subsets of the propagation phases fixed across an incident energy bracket."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import resolved_transfer as rt
from .data import save, sha
from .g_return import jsonable

rs = rt.rs
ds = rs.ds
rp = rs.rp
km = rs.km


def pick(w, kind):
    orb = w["labels"][:, 0]
    if kind == "ground":
        return orb == w["visible"][0]
    if kind == "second":
        return np.isin(orb, w["visible"][1:])
    if kind == "other":
        return ~np.isin(orb, w["visible"])
    if kind == "all":
        return np.ones(len(orb), bool)
    raise ValueError(kind)


def modify(d, i, rate, shift):
    shape, law = divmod(i, len(rp.IDS))
    if not rp.RESOLVED[law] and rate:
        raise ValueError("This test requires separate momenta")
    p = rp.Profile(d, rp.SHAPES[shape])
    a, phi, u = p.inputs(np.array([law]), np.array([rate]))
    groups = ("ground", "second", "other", "all")
    step = np.zeros((len(groups) + 1, *p.b.shape))
    for h, (j, w) in enumerate(d.packets.items()):
        pj = rp.channels(w, j)[0]
        q = rp.channels(dict(w, energy=round(float(w["energy"]) + shift, 3)), j)[0]
        length = rp.SHAPES[shape].radius * (np.pi if rp.ARC[law] else 1.0)
        for k, g in enumerate(groups, 1):
            step[k, h, :, : len(q)] = length * (q - pj) * pick(w, g)
    change = rp.return_delta(p.b, a, phi + step, u)
    err = abs((abs(p.b + change) ** 2 - abs(p.b) ** 2).sum(axis=-1)).max()
    if err > 1e-8:
        raise ArithmeticError("Flux lost")
    return p.counts(np.take_along_axis(change, p.ix[None], axis=-1))


def study(nodes, beam, extra, joint, out):
    info, rate, rms, angular, other = rs.load(nodes, beam, extra)
    report = json.loads(joint.read_bytes())
    if report["code"] != sha(rt.__file__):
        raise ValueError("Stale fit")
    result = dict(code=sha(__file__), joint=sha(joint), digest=info["digest"], cases={})
    mixes = {
        k: report["cases"][k]["weights"]
        for k in ("resolved-control", "resolved-wide-angles")
    }
    ids = sorted({i for mix in mixes.values() for i, w in mix})
    for j, n in enumerate(rs.BOTH):
        center = ds.et.search.Detector(ds.sw.LOCAL, extra, n, 54.4)
        for k, h in enumerate(rs.ANG[1:], 1):
            sides = []
            for u in (-h, h):
                d = km.ks.Offset(extra, n, round(54.4 + u, 3))
                sides.append(
                    {
                        i: np.stack(
                            (modify(center, i, rate[i], u), modify(d, i, rate[i], -u))
                        )
                        for i in ids
                    }
                )
            for name, mix in mixes.items():

                def score(x):
                    y = x[..., 0] / x[..., 1]
                    signed = ds.et.signed(km.ROWS, y)
                    err = abs(signed[..., km.ALL])
                    return dict(
                        prediction=y,
                        signed=signed,
                        passes=(err <= 1).sum(axis=-1),
                        worst=err.max(axis=-1),
                        rms=np.mean(err**2, axis=-1) ** 0.5,
                    )

                left, right = (rt.pool(side, mix) for side in sides)
                mid = rt.pool(angular, mix)
                v = rs.fold(left, mid[0, j], right)
                np.testing.assert_allclose(v[0, 0], mid[0, j], atol=2e-10, rtol=0.0)
                np.testing.assert_allclose(v[1, 0], mid[k, j], atol=2e-10, rtol=0.0)
                result["cases"][f"{name}-{n}-{h}"] = score(v)
    save(out, jsonable(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("nodes", "beam", "extra", "joint", "out"):
        parser.add_argument(name, type=Path)
    study(**vars(parser.parse_args()))
