"""Rebuild two frozen event mixtures on the original multi-energy detectors."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import dual_mixture as dm
from .data import save, sha
from .g_return import jsonable

da = dm.da


def combine(mix, source, field):
    if min(w for _, w in mix) < 0 or abs(sum(w for _, w in mix) - 1) > 1e-10:
        raise ValueError("Invalid event probabilities")
    return sum(w * np.asarray(source[i][field]) for i, w in mix)


def early_counts(rows, values):
    """Reconstruct the archived 16.5 eV count pairs from the same-angle yields."""
    p = {
        r["angle"]: v
        for r, v in zip(rows, values, strict=True)
        if r["channel"] == "two_p"
    }
    den = np.array(
        [
            p[r["angle"]] if r["channel"] in ("lam", "real", "imag") else 1.0
            for r in rows
        ]
    )
    if not min(den) > 0:
        raise ArithmeticError("Nonpositive 2p yield")
    return np.column_stack((values * den, den))


def init(folder, specs):
    global model, extra, components
    model = da.sw.Model(da.sw.LOCAL)
    extra = folder
    components = specs


def component(i):
    pair, law = divmod(i, len(da.ds.IDS))

    def run(key, delta=0):
        return da.replay(model, extra, key, pair, law, components[i], delta)

    b = {key: run(key) for key in model.beams}
    for n in (34, 36):
        for d in (-0.025, -0.01, 0.01, 0.025):
            b[n, d] = run(f"{n}-54.4", d)
    return i, b


def transfer(rows, fletcher, mix, runs, case, labels):
    def score(e, pair):
        y = da.ar.f.spin.asymmetry(*pair)
        r = fletcher.get(f"{e:g}")
        return dict(pair=pair, **(da.ar.f.score(y, r) if r else {"asymmetry": y}))

    result = {"beams": {}, "widths": {}}
    b = result["beams"]
    data = np.array(case["original_counts"])
    for key in runs[mix[0][0]]:
        if not isinstance(key, str):
            continue
        n, e = map(float, key.split("-"))
        parts = {i: runs[i][key] for i, w in mix}
        if "pair" in next(iter(parts.values())):
            t = score(e, combine(mix, parts, "pair"))
            if key == "36-147":
                other = {i: p["sensitivity"]["packet"] for i, p in parts.items()}
                t["packet"] = score(e, combine(mix, other, "pair"))
        else:
            if e == 54.4:
                counts = combine(mix, parts, "counts")
                t = da.ea.read(rows["54.4"], counts)
                if n != 12:
                    td = da.ar.third_debit
                    y = combine(
                        mix, {i: p["third"] for i, p in parts.items()}, "prediction"
                    )
                    err = np.array(
                        [
                            td.mixture.signed_error(v, r)
                            for v, r in zip(y, td.readings(), strict=True)
                        ]
                    )
                    t["third"] = dict(
                        prediction=y, signed_bars=err, passes=sum(abs(err) <= 2)
                    )
            elif e == 16.5:
                pairs = {
                    i: {"counts": early_counts(rows["16.5"], part["prediction"])}
                    for i, part in parts.items()
                }
                counts = combine(mix, pairs, "counts")
                t = da.ea.read(rows["16.5"], counts)
                t["counts"] = counts
            else:
                # The remaining measurements are absolute yields.
                y = combine(mix, parts, "prediction")
                t = da.pool.score(rows[f"{e:g}"], y)
                if e == 100:
                    t["training_passes"] = sum(abs(t["signed"][:25]) <= 1)
            use = [k for k, (v, m, j) in enumerate(labels) if n == m and e == v]
            if use:
                expected = data[use]
                if e == 54.4:
                    np.testing.assert_allclose(counts, expected, rtol=0.0, atol=2e-9)
                else:
                    np.testing.assert_allclose(
                        expected[:, 1], 1.0, rtol=0.0, atol=1e-12
                    )
                np.testing.assert_allclose(
                    t["prediction"][: len(use)],
                    expected[:, 0] / expected[:, 1],
                    rtol=0.0,
                    atol=2e-9,
                )
        b[key] = t
    pair = (
        np.array([1.0, 2.0, 1.0])
        @ np.array([b[f"34-{e}"]["pair"] for e in (55.4, 57, 58.6)])
        / 4
    )
    result["bracket"] = score(57, pair)
    for n in (34, 36):
        for width in (0.01, 0.025):
            a, c = [
                combine(mix, {i: runs[i][n, d] for i, w in mix}, "counts")
                for d in (-width, width)
            ]
            x = da.ea.fold(a, b[f"{n}-54.4"]["counts"], c)
            result["widths"][f"{n}-{width:g}"] = dict(
                left=a, right=c, folded=da.ea.read(rows["54.4"], x)
            )
    return result


def study(nodes, extra, mixture, out, workers):
    info, _, rates, _, _ = da.load(nodes, extra)
    a = json.loads(mixture.read_bytes())
    if a["digest"] != info["shards_sha"] or a["code"] != sha(dm.__file__):
        raise ValueError("Different calibration library")
    choices = {k: a["cases"][k] for k in ("shape", "shape-with50")}
    spec = {i: rates[i] for c in choices.values() for i, w in c["weights"]}
    with ProcessPoolExecutor(
        solver_workers(workers), initializer=init, initargs=(extra, spec)
    ) as pool:
        runs = dict(pool.map(component, sorted(spec)))
    data = json.loads(da.sw.RECORD.read_bytes())["interior"]
    results = {
        name: transfer(
            data["measurements"], data["fletcher"], c["weights"], runs, c, a["labels"]
        )
        for name, c in choices.items()
    }
    save(
        out,
        jsonable(
            dict(
                code=sha(__file__),
                mixture=sha(mixture),
                rates={str(i): k for i, k in spec.items()},
                results=results,
                max_defect=max(
                    v["flux_defect"] for b in runs.values() for v in b.values()
                ),
                max_integral_change=max(
                    v.get("integral_change", 0)
                    for b in runs.values()
                    for v in b.values()
                ),
            )
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("nodes", "extra", "mixture", "out"):
        p.add_argument(key, type=Path)
    p.add_argument("workers", type=int)
    study(**vars(p.parse_args()))
