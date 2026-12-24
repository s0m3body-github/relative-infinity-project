"""Resolve a whole-target change of the 20 degree normalized 2p count by partial wave."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import transit_predict as p
from .data import save, sha
from .g_return import jsonable

ROOT = Path("repo/continuity")
AUDIT = ROOT / "hydrogen-transit-audit.json"
SCORE = ROOT / "hydrogen-transit-score.json"
WEIGHT = p.ds.WEIGHT
N = 36
E = 54.4
ROW = 96


def interference(x, y, w):
    """Split the cross terms symmetrically between initial and final states."""
    return ((y - x) * (y + x).sum(axis=0).conj()).real @ w


def ratio_terms(a, b, v):
    if min(a[1], b[1]) <= 0 or not np.allclose(
        v.sum(axis=0), b - a, atol=2e-10, rtol=0.0
    ):
        raise ValueError("Invalid count change")
    return (v @ np.array([1.0, -0.5 * (a[0] / a[1] + b[0] / b[1])])) / (
        0.5 * (a[1] + b[1])
    )


def separate(d, jumps, release):
    """Bare low partials and their added returns, with the remaining background first."""
    angle = d.det.angles.index(20)
    amp = np.zeros((33, 2, 2), complex)
    speed = d.speed[angle, 2:, None]
    amp[0] = d.base[angle, 2:]
    total = np.zeros(33)
    total[0] = d.total[-1]
    for j, k, h, col in d.modes:
        if h != 2:
            continue
        if release[j][:, k].any():
            raise ValueError("Unexpected release into a bound 2p channel")
        bare = col[angle, :, None] * d.packets[j]["start"][:, k]
        amp[j] += bare
        amp[0] -= bare
        amp[16 + j] += col[angle, :, None] * jumps[j][0, :, k]
    for j, k, old, weight in d.parts:
        bare = weight * (abs(old[-1]) ** 2 @ WEIGHT)
        total[j] += bare
        total[0] -= bare
        total[16 + j] += (
            weight * (abs(old[-1] + jumps[j][0, :, k]) ** 2 @ WEIGHT) - bare
        )
    amp *= np.sqrt(speed * np.array([[1.0], [2.0]]))
    z = np.array([(abs(amp.sum(axis=0)) ** 2 @ WEIGHT).sum(), total.sum()])
    np.testing.assert_allclose(z, d.counts(jumps, release)[ROW], rtol=0.0, atol=2e-10)
    return z, (amp.reshape(33, 4), total)


def split_forward(x, z):
    return np.column_stack((interference(x[0], z[0], np.tile(WEIGHT, 2)), z[1] - x[1]))


def study(
    folder,
    extra,
    source,
    full,
    forecast,
    out,
    row=ROW,
    extract=separate,
    split=split_forward,
    code=__file__,
):
    info = json.loads(forecast.read_bytes())
    original = json.loads(AUDIT.read_bytes())
    if (info["n"], info["key"], info["energy"]) != (N, "p1", E) or info["record"][
        "fit"
    ] != sha(SCORE):
        raise ValueError("Wrong wave")
    if info["inputs"] != {
        str(j): sha(p.full.path(full, N, "p1", E, j)) for j in range(113)
    }:
        raise ValueError("Unverified refinement")
    m = p.ds.sw.Model(folder)
    _, _, _, det = m.beams["36-54.4"]
    old = p.fa.pool.pb.packets(folder, extra, N, E, p.fa.pool.WIDE)
    new, raw = p.enlarged(full, N, "p1", E)
    a = p.fa.Direct(N, E, old, det, det.run)
    b = p.fa.Direct(N, E, new, det, raw)
    record = p.fits(source, SCORE)
    if jsonable(record) != original["record"]:
        raise ValueError("Calibration changed")
    result = dict(
        code=sha(code),
        forward=sha(__file__),
        forecast=sha(forecast),
        audit=sha(AUDIT),
        detector=sha(p.__file__),
        row=p.gt.fs.km.ROWS[row],
        cases={},
        defect=0.0,
        replay=0.0,
    )
    for key, mix in record["mix"].items():
        y = np.zeros((2, 2))
        v = np.zeros((33, 2))
        for i, w in mix:

            def evaluate(d):
                change, rel, err = p.scatter(d.packets, *record["specs"][i])
                result["defect"] = max(result["defect"], err)
                return extract(d, change, rel)

            c, x = evaluate(a)
            f, z = evaluate(b)
            y += w * np.stack((c, f))
            v += w * split(x, z)
        s = ratio_terms(*y, v)
        z = y[:, 0] / y[:, 1]
        ref = [
            original["results"][key]["beams"]["36-54.4"]["prediction"][row],
            info["results"][key]["prediction"][row],
        ]
        np.testing.assert_allclose(z, ref, rtol=0.0, atol=2e-9)
        result["replay"] = max(result["replay"], max(abs(z - ref)))
        terms = s[1:17] + s[17:]
        rank = np.argsort(-abs(terms))
        result["cases"][key] = dict(
            counts=y,
            prediction=z,
            parts=v,
            terms=s,
            joint=terms,
            background=s[0],
            numerator_only=y[1, 0] / y[0, 1],
            denominator_only=y[0, 0] / y[1, 1],
        )
        print(
            key,
            z,
            s[0],
            s[1:17].sum(),
            s[17:].sum(),
            [(int(j + 1), round(terms[j], 7)) for j in rank[:5]],
            flush=True,
        )
    save(out, jsonable(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "source", "full", "forecast", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
