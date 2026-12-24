"""Decompose changes of the frozen angular ratios using exact count differences."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import geometry_line as gl
from . import geometry_detector as gd
from .data import save, sha
from .g_return import jsonable

fs = gl.fs
ds = gl.ds
gp = gl.gp
fa = gd.fa


def split(old, new, weights):
    a, b = weights @ old, weights @ new
    if min(a[1], b[1]) <= 0:
        raise ArithmeticError("Nonpositive yield")
    y = np.array([v[0] / v[1] for v in (a, b)])
    terms = weights * ((new - old) @ np.array([1.0, -y.mean()])) / np.mean([a[1], b[1]])
    np.testing.assert_allclose(terms.sum(), y[1] - y[0], atol=2e-12, rtol=0.0)
    return y, terms


def study(source, extra, detector, line, out):
    base = json.loads(gp.ROOT.read_bytes())["coherent"]["all"]
    scan = json.loads(line.read_bytes())
    specs = []
    weights = []
    for index, w in base["weights"]:
        for k, t, x, mass in fa.records(index):
            shape, law = divmod(k, 192)
            with np.load(source / f"{shape:03d}.npz", allow_pickle=False) as rec:
                rate = rec["rate"][law]
            specs.append((index, k, shape, law, rate, x))
            weights.append(mass * w)
    weights = np.array(weights)
    info = dict(
        code=sha(__file__),
        line=sha(line),
        source=sha(gp.ROOT),
        detector=sha(gd.__file__),
        specs=specs,
        weights=weights,
        inputs={},
        comparisons={},
        folds={},
        defect=0.0,
        replay=0.0,
        baseline={},
    )
    arms = {}
    offsets = (0.01, 0.025, 0.05, 0.1, 0.2)
    for h, n in enumerate(fs.BOTH):
        d = ds.et.search.Detector(ds.sw.LOCAL, extra, n, 54.4)
        for u in [0, *[y for x in offsets for y in (-x, x)]]:
            e = round(54.4 + u, 3)
            if u == 0:
                det = d
                expected = np.array(base["details"]["counts"])[0, h]
            else:
                det = gp.fm.rb.ks.Offset(extra, n, e)
                path = detector / f"{n}-{e}.json"
                saved = json.loads(path.read_bytes())
                if (
                    saved["code"] != info["detector"]
                    or saved["original"] != info["source"]
                ):
                    raise ValueError("Detector changed")
                expected = np.array(saved["frozen"]["counts"])
                info["inputs"][path.name] = sha(path)
            z = []
            for index, k, shape, law, rate, x in specs:
                v, defect = gl.g.samples(
                    det, gl.rp.SHAPES[shape], law, rate, np.array([x]), np.ones((1, 1))
                )
                z.append(v[0])
                info["defect"] = max(info["defect"], defect)
            z = np.stack(z)
            actual = np.einsum("i,ijk->jk", weights, z)
            info["replay"] = max(info["replay"], abs(actual - expected).max())
            # For these old beams the two detector replays differ in their *bare*
            # low-J columns. Independently compare every signed detector residual.
            signed = lambda v: ds.et.signed(fs.km.ROWS, v[:, 0] / v[:, 1])
            error = abs(signed(actual) - signed(expected))
            info["baseline"][f"{n}-{e}"] = dict(
                counts=abs(actual - expected).max(),
                signed=error.max(),
                row=int(error.argmax()),
            )
            print(n, e, abs(actual - expected).max(), error.max(), flush=True)
            np.testing.assert_allclose(
                signed(actual), signed(expected), atol=2e-5, rtol=0.0
            )
            np.testing.assert_array_equal(
                abs(signed(actual)) <= 1, abs(signed(expected)) <= 1
            )
            arms[n, u] = z
            print(n, e, info["replay"], flush=True)
        for j, u in enumerate(offsets):
            z = gp.fm.rb.fold(arms[n, -u], arms[n, 0], arms[n, u])
            arms[n, "fold", u] = z
            y = np.einsum("i,ijk->jk", weights, z)
            if j < 4:
                np.testing.assert_allclose(
                    y,
                    np.array(base["details"]["counts"])[j + 1, h],
                    rtol=0.0,
                    atol=2e-9,
                )
            info["folds"][f"{n}-{u}"] = fa.ra.da.ea.read(fs.km.ROWS, y)

    def compare(key, a, b):
        t = {}
        for i in [68, 63, 96, 99]:
            y, terms = split(a[:, i], b[:, i], weights)
            t[str(i)] = dict(y=y, terms=terms, gross=abs(terms).sum())
        info["comparisons"][key] = t

    for u in [0, *[y for x in offsets for y in (-x, x)]]:
        compare(f"basis-{u}", arms[34, u], arms[36, u])
    for n in fs.BOTH:
        for u in offsets:
            compare(f"{n}-width-{u}", arms[n, 0], arms[n, "fold", u])
            for side in (-u, u):
                compare(f"{n}-side-{side}", arms[n, 0], arms[n, side])
        line_counts = np.array(scan["targets"][str(n)]["results"]["all"]["counts"])
        for u in (-0.01, 0.01):
            k = np.argmin(abs(np.array(scan["energies"]) - 54.4 - u))
            pred = line_counts[k, fs.HIGHLIGHTS.index(68)]
            full = np.einsum("i,ij->j", weights, arms[n, u][:, 68])
            info["comparisons"][f"{n}-phase-{u}"] = dict(phase=pred, full=full)
    save(out, jsonable(info))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "extra", "detector", "line", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
