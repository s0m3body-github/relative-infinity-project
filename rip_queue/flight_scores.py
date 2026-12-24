"""Frozen hydrogen event distributions and archived detector checks for finite memory."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from . import flight_memory as fm
from . import resolved_middle as rm
from .data import save, sha
from .g_return import jsonable

joint = rm.joint
km = rm.rs.km
ds = fm.ds
rp = fm.rp
HEAD = rm.PRESERVE
HIGHLIGHTS = HEAD + [63, 99]
W = (0.0, *fm.WIDTHS)
BOTH = fm.BOTH
ROOT = ds.sw.RECORD.parent
SOURCES = {
    k: ROOT / f"hydrogen-resolved-{k}.json"
    for k in ("spin", "joint", "middle", "holdout", "verify", "audit", "panel")
}
STRIDE = len(rp.IDS) * len(rp.SHAPES)
ROWS = ds.rows()


def labels():
    return [(e, n, j, r) for n, e in km.OLD for j, r in enumerate(ROWS[str(e)])]


def control(t):
    e, n, i, r = t
    return (e == 100 and i < 25) or r["priority"]


def frozen():
    t = {k: json.loads(SOURCES[k].read_bytes()) for k in ("spin", "joint", "middle")}
    return {
        **{
            k: t["spin"]["examples"][k]["weights"]
            for k in ("resolved-angles-both", "all-both")
        },
        "resolved-medium": t["middle"]["cases"]["resolved-medium"]["weights"],
        "resolved-control": t["joint"]["cases"]["resolved-control"]["weights"],
    }


def solve(data, obs, ids):
    return km.decide(data, obs, ids)


def spin_pairs(pair):
    keys = fm.spin.KEYS
    band = fm.spin.fold(pair[..., [keys.index((34, e)) for e in (55.4, 57, 58.6)], :])
    return np.concatenate((pair[..., :15, :], band[..., None, :]), axis=-2)


def spin_labels():
    return [
        (e, n, k, r)
        for n, e in [*fm.spin.KEYS[:15], (34, "width")]
        for k, r in joint.spin_rows(57 if e == "width" else e)
    ]


def table(pair):
    s, t = np.moveaxis(spin_pairs(pair), -1, 0)
    return np.repeat(np.stack((s - t, s + 3 * t), axis=-1), 2, axis=-2)


def score(a, c, pair):
    y = a[..., 0] / a[..., 1]
    err = ds.et.signed(km.ROWS, y)
    z = ds.et.signed([r[-1] for r in labels()], c)
    q = table(pair)
    spin = ds.et.signed([r[-1] for r in spin_labels()], q[..., 0] / q[..., 1])
    if not all(np.isfinite(v).all() for v in (err, z, spin)):
        raise ArithmeticError("Invalid scores")
    return err, z, spin


def report(a, c, pair):
    err, z, spin = score(a, c, pair)
    return dict(
        counts=a,
        signed=err,
        other=c,
        other_signed=z,
        spin_pairs=pair,
        spin_signed=spin,
        priority=(abs(err[..., km.ALL]) <= 1).sum(axis=-1),
        headline=(abs(err[..., HEAD]) <= 1).sum(axis=-1),
        with70=(abs(err[..., HIGHLIGHTS]) <= 1).sum(axis=-1),
        controls=sum(abs(z[i]) <= 1 for i, t in enumerate(labels()) if control(t)),
        spin_passes=sum(
            abs(spin[i]) <= 1 for i, t in enumerate(spin_labels()) if t[1] != 12
        ),
        james=(a[..., 105, 0] / a[..., 105, 1] - 2.13) / 0.213,
    )


def shard(nodes, source, i, inputs):
    f = nodes / f"{i:03d}.npz"
    with np.load(f, allow_pickle=False) as rec, np.load(
        source / f.name, allow_pickle=False
    ) as prior:
        if (
            int(rec["index"]) != i
            or str(rec["fit"]) != sha(source / f.name)
            or json.loads(str(rec["inputs"])) != inputs
        ):
            raise ValueError(f"Different library {f}")
        ids = rec["ids"]
        rate = prior["rate"]
        use = np.flatnonzero(rate > 0)
        if i == 0:
            use = np.union1d(use, np.flatnonzero(rate == 0)[:1])
        np.testing.assert_array_equal(ids, use)
        if not len(ids):
            return None
        np.testing.assert_array_equal(rec["rate"], rate[ids])
        a, c, p = rec["angular"], rec["other"], rec["pairs"]
        if (
            not all(np.isfinite(v).all() for v in (a, c, p))
            or np.min(a[..., 1]) <= 0
            or np.min(p) < 0
            or not float(rec["defect"]) < 1e-8
        ):
            raise ValueError("Invalid record")
        np.testing.assert_allclose(
            a[0, :, 0], prior["angular"][ids], atol=2e-9, rtol=0.0
        )
        np.testing.assert_allclose(
            c[0, :, [j for j, t in enumerate(labels()) if t[0] != 100 or t[2] < 25]].T,
            prior["other"][ids],
            atol=2e-9,
            rtol=0.0,
        )
        return i * len(rp.IDS) + ids, a, c, p, float(rec["defect"])


def load(nodes, source, extra, selected=None):
    inputs = fm.stamp(ds.sw.LOCAL, extra)
    parts = []
    digest = hashlib.sha256()
    for i in range(len(rp.SHAPES)):
        if selected is not None and i not in selected:
            continue
        v = shard(nodes, source, i, inputs)
        if v is not None:
            parts.append(v)
        digest.update(sha(nodes / f"{i:03d}.npz").encode())
    data = [np.concatenate([t[j] for t in parts], axis=int(j > 0)) for j in range(4)]
    return (
        dict(
            inputs=inputs,
            defect=max(t[4] for t in parts),
            digest=digest.hexdigest(),
            code=sha(__file__),
            sources={k: sha(p) for k, p in SOURCES.items()},
        ),
        *data,
    )


def pooled(ids, a, c, p, mix):
    indices, weights = zip(*mix, strict=True)
    loc = np.searchsorted(ids, indices)
    np.testing.assert_array_equal(ids[loc], indices)
    if min(weights) < 0 or abs(sum(weights) - 1) > 1e-10:
        raise ValueError("Bad mixture")
    return tuple(np.einsum("i,fi...->f...", weights, v[:, loc]) for v in (a, c, p))


def replay(ids, a, c, p):
    results = {}
    spin = json.loads(SOURCES["spin"].read_bytes())
    hold = json.loads(SOURCES["holdout"].read_bytes())
    joint_data = json.loads(SOURCES["joint"].read_bytes())
    for name, mix in frozen().items():
        z, b, q = pooled(ids, a, c, p, mix)
        if name in spin["examples"]:
            ref = spin["examples"][name]
            np.testing.assert_allclose(z[0, :4], ref["angular"], rtol=0.0, atol=2e-9)
            np.testing.assert_allclose(
                b[0, [j for j, t in enumerate(labels()) if t[0] != 100 or t[2] < 25]],
                ref["other"],
                rtol=0.0,
                atol=2e-9,
            )
            for h, n in enumerate(BOTH):
                np.testing.assert_allclose(
                    b[0, h * 94 + 25 : h * 94 + 52],
                    ref["elastic"][h],
                    rtol=0.0,
                    atol=2e-9,
                )
            for j, (n, e) in enumerate([*fm.spin.KEYS[:15], (34, "width")]):
                np.testing.assert_allclose(
                    spin_pairs(q[0])[j],
                    ref["spin"][f"{n}-{e}"]["pair"],
                    atol=2e-9,
                    rtol=0.0,
                )
        if name != "resolved-control":
            for j, n in enumerate(BOTH):
                np.testing.assert_allclose(
                    z[0, 4, j],
                    hold["cases"][f"{name}-{n}"]["folded"]["counts"],
                    rtol=0.0,
                    atol=2e-9,
                )
        else:
            np.testing.assert_allclose(
                ds.et.signed(km.ROWS, z[0, :4, ..., 0] / z[0, :4, ..., 1]),
                joint_data["cases"][name]["errors"],
                atol=1e-7,
                rtol=0.0,
            )
        results[name] = {k: report(z[j], b[j], q[j]) for j, k in enumerate(fm.FAMILIES)}
    return results


def singles(ids, a, c, pair):
    data = {}
    for j, key in enumerate(fm.FAMILIES):
        err, z, s = score(a[j], c[j], pair[j])
        e = abs(err)
        pass_count = (e[..., km.ALL] <= 1).sum(axis=-1)
        good = (abs(z[:, [i for i, t in enumerate(labels()) if control(t)]]) <= 1).all(
            axis=1
        ) & (
            abs(s[:, [i for i, t in enumerate(spin_labels()) if t[1] != 12]]) <= 1
        ).all(
            axis=1
        )
        for tag, sel in (
            ("resolved", rp.RESOLVED[ids % len(rp.IDS)]),
            ("common", ~rp.RESOLVED[ids % len(rp.IDS)]),
        ):
            take = sel | (ids == 0)
            ok = good & take
            back = (e[..., rm.rs.BACK] <= 1).all(axis=(2, 3))
            f = (e[..., 96] <= 1).all(axis=2)
            rat = (e[..., 68] <= 1).all(axis=2)
            keep = ok & (e[..., 15] <= 1).all(axis=(1, 2))
            score_low = pass_count.min(axis=(1, 2))
            k = np.lexsort((e[..., km.ALL].max(axis=(1, 2, 3)), -score_low, ~keep))[0]
            data[key + "-" + tag] = dict(
                size=sum(take),
                controlled=sum(ok),
                forward=(f & take[:, None]).sum(axis=0),
                back=(back & take[:, None]).sum(axis=0),
                stable_back=sum(back.all(axis=1) & ok),
                ratio=(rat & take[:, None]).sum(axis=0),
                joint=((f & rat) & take[:, None]).sum(axis=0),
                best=pass_count[take, 0].min(axis=1).max(),
                winner=int(ids[k]) if keep[k] else None,
                score=pass_count[k] if keep[k] else None,
            )
    return data


def study(nodes, source, extra, out):
    info, ids, a, c, p = load(nodes, source, extra)
    info.update(
        size=len(ids), frozen=replay(ids, a, c, p), singles=singles(ids, a, c, p)
    )
    save(out, jsonable(info))
    print(len(ids), info["defect"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("nodes", "source", "extra", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
