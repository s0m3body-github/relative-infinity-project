"""Replace three samples of a length by a continuous distribution at fixed variance."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from . import flight_origin as fo
from .data import save, sha
from .g_return import jsonable

fs = fo.fs
fm = fs.fm
rp = fs.rp


def uniform(order):
    x, w = roots_legendre(order)
    return np.sqrt(1.5) * x, w / 2


def average(values, weights):
    return np.einsum("i,i...->...", weights, values)


def samples(d, shape, law, rate, x, spin=False):
    p = rp.Profile(d, shape)
    a, phi, u = p.inputs(np.array([law]), np.array([rate]))
    travel = p.wave[int(rp.RESOLVED[law])] * (np.pi if rp.ARC[law] else 1.0)
    out = []
    defect = 0.0
    for i in range(0, len(x), 48):
        z = rp.return_delta(p.b, a, phi + x[i : i + 48, None, None, None] * travel, u)
        flux = abs(p.b + z) ** 2
        defect = max(defect, abs(flux.sum(axis=-1) - 1.0).max())
        if spin:
            active = (flux * d.active).sum(axis=-1)
            if d.key == (36, 147):
                active += d.raw[1:17] - (abs(p.b) ** 2 * d.active).sum(axis=-1)
            v = d.weights @ d.raw + np.einsum(
                "j,bjs->bs", d.weights[1:17], active - d.raw[1:17]
            )
        else:
            v = p.counts(np.take_along_axis(z, p.ix[None], axis=-1), None)
            if not d.beam:
                v = v[..., 0]
                if d.e == 100:
                    v = np.column_stack((v, fm.spin.elastic(d, z)))
        out.append(v)
    if defect > 1e-8:
        raise ArithmeticError("Unbalanced response")
    return np.concatenate(out), defect


def resample(nodes, source, extra, keys):
    fm.init(fs.ds.sw.LOCAL, extra, source)
    rules = {f"uniform-{k}": uniform(k) for k in (16, 64, 256, 1024)}
    rules.update(
        fixed=(np.array([0]), np.array([1.0])),
        triplet=(np.array([-1.0, 0.0, 1.0]), np.array([0.25, 0.5, 0.25])),
    )
    abscissa = np.concatenate([x for x, w in rules.values()])
    stats = dict(defect=0.0, triplet=0.0, fixed=0.0)
    corrections = {}
    for index in keys:
        fam, design = divmod(index, fs.STRIDE)
        i, law = divmod(design, len(rp.IDS))
        with np.load(nodes / f"{i:03d}.npz", allow_pickle=False) as rec:
            k = np.flatnonzero(rec["ids"] == law).item()
            rate = rec["rate"][k]
            original = [rec[tag][[0, fam], k] for tag in ("angular", "other", "pairs")]

        def get(d, spin=False):
            v, err = samples(
                d, rp.SHAPES[i], law, rate, abscissa * fm.SPREAD[fam - 5], spin
            )
            stats["defect"] = max(stats["defect"], err)
            values = []
            for x, w in rules.values():
                values.append(average(v[: len(w)], w))
                v = v[len(w) :]
            return np.stack(values)

        nominal = {k: get(d) for k, d in fm.targets.items()}
        a = []
        for n in fs.BOTH:
            c = nominal[n, 54.4]
            a.append(
                np.stack(
                    [
                        c,
                        *[
                            fm.rb.fold(get(fm.offsets[n, -h]), c, get(fm.offsets[n, h]))
                            for h in fm.WIDTHS
                        ],
                    ],
                    axis=1,
                )
            )
        actual = [
            np.stack(a, axis=2),
            np.concatenate([v for (n, e), v in nominal.items() if e != 54.4], axis=1),
            np.stack([get(fm.spin.targets[k], True) for k in fm.spin.KEYS], axis=1),
        ]
        for old, v in zip(original, actual, strict=True):
            np.testing.assert_allclose(old, v[-2:], rtol=0.0, atol=2e-9)
            for k, tag in enumerate(("fixed", "triplet")):
                stats[tag] = max(stats[tag], abs(v[k - 2] - old[k]).max())
        corrections[index] = [v - v[-1] for v in actual]
        print(index, flush=True)
    return rules, stats, corrections


def study(nodes, source, extra, panel, origin, out, cache=None):
    base = json.loads(panel.read_bytes())
    choices = json.loads(origin.read_bytes())
    if choices["panel"] != sha(panel) or base["inputs"] != fm.stamp(
        fs.ds.sw.LOCAL, extra
    ):
        raise ValueError("Changed inputs")
    fits = {k: choices["cases"][k] for k in ("length-256", "hybrid-width")}
    keys = sorted(
        {i for t in fits.values() for i, w in t["weights"] if i >= 5 * fs.STRIDE}
    )
    rules, stats, corrections = resample(nodes, source, extra, keys)
    if cache is not None:
        np.savez_compressed(
            cache,
            keys=keys,
            orders=list(rules),
            origin=sha(origin),
            code=sha(__file__),
            **{
                name: np.stack([corrections[i][j] for i in keys])
                for j, name in enumerate(("angular", "other", "pairs"))
            },
        )
    results = {}
    for name, t in fits.items():
        fields = []
        for j, key in enumerate(("counts", "other", "spin_pairs")):
            fields.append(
                np.array(t["details"][key])
                + sum(
                    w * corrections[k][j] for k, w in t["weights"] if k in corrections
                )
            )
        results[name] = {
            key: fs.report(*(v[i] for v in fields)) for i, key in enumerate(rules)
        }
    save(
        out,
        jsonable(
            dict(
                origin=sha(origin),
                code=sha(__file__),
                stats=stats,
                results=results,
                components=keys,
            )
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("nodes", "source", "extra", "panel", "origin", "out"):
        parser.add_argument(k, type=Path)
    parser.add_argument("--cache", type=Path)
    study(**vars(parser.parse_args()))
