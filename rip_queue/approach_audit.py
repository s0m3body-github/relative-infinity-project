"""Finite energy mixtures for the two archived spin responses. No refit."""

import argparse
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from . import approach_beam as beam
from . import approach_bounds
from .data import save, sha
from .g_return import jsonable

REPORT = Path("repo/continuity/hydrogen-approach-grid.json")
ATOMS = ("34", "36")


def envelope(pairs, lower):
    """Check a quadratic majorant of numerator minus lower times denominator."""
    if 0 not in pairs or min(pairs) != -max(pairs) or max(pairs) <= 0:
        raise ValueError("Need a centre and opposite endpoints")
    q = {}
    for d, (num, den) in pairs.items():
        if den <= 0:
            raise ValueError("Nonpositive intensity")
        q[d] = Fraction(num) - lower * Fraction(den)
    h = max(q)
    c = q[0]
    a = (q[h] - q[-h]) / (2 * h)
    b = (2 * c - q[h] - q[-h]) / (2 * h**2)
    if c <= 0 or b <= 0 or any(v > c + a * d - b * d * d for d, v in q.items()):
        raise ValueError("No concave upper bound through the three chosen nodes")
    return c, a, b


def check_mixture(counts, weights, rows):
    """Pool incident populations, including count denominators, before division."""
    if min(weights.values()) < 0 or sum(weights.values()) != 1:
        raise ValueError("Invalid beam distribution")
    passed = 0
    for i, row in enumerate(rows):
        if not row["priority"]:
            continue
        num, den = (
            sum(w * Fraction(float(counts[h][i, k])) for h, w in weights.items())
            for k in (0, 1)
        )
        if den <= 0:
            raise ValueError("Empty detector")
        passed += (
            Fraction(str(row["lower"])) <= num / den <= Fraction(str(row["upper"]))
        )
    return passed


def scan(folder, rows, pairs):
    # Offsets are integer meV, including zero. Preserve the sign even on a skew beam.
    offsets = sorted(round(h * 1000) for h in beam.OFFSETS)
    nodes = [0] + [s * h for h in offsets for s in (-1, 1)]
    examples = beam.score.record()["examples"]
    runs = {c["index"]: {} for c in examples}
    for n in ATOMS:
        for d in nodes:
            energy = (54400 + d) / 1000
            raw = (
                beam.orbital_shape.raw_target(int(n), energy, folder)
                if d
                else beam.t.rp.source(beam.t.donors.INPUT)[n + "-54.4"]["run"]
            )
            for case in examples:
                q = beam.counts(case, n, energy, raw)["counts"]
                if not np.all(np.isfinite(q)) or np.any(q[:, 1] <= 0):
                    raise ArithmeticError("Invalid detector counts")
                runs[case["index"]].setdefault(n, {})[d] = q
    (i,) = [
        k for k, r in enumerate(rows) if r["angle"] == 20 and r["channel"] == "p_over_Q"
    ]
    (j,) = [
        k
        for k, r in enumerate(rows)
        if r["angle"] == 140 and r["channel"] == "s_over_p"
    ]
    lower = Fraction(str(rows[i]["lower"]))
    output = {}
    for index, counts in runs.items():
        grid = {
            d: {
                "forward": counts["34"][d][i],
                "backward": {n: counts[n][d][j] for n in ATOMS},
            }
            for d in nodes
        }
        c, a, b = envelope({d: r["forward"] for d, r in grid.items()}, lower)
        h = max(nodes)
        tail = c / (2 * b * h**2)
        weights = {-h: tail, 0: 1 - 2 * tail, h: tail}
        passes = {}
        for h in offsets:
            passes[h] = []
            for n in ATOMS:
                v = counts[n]
                summed = v[-h] + 2 * v[0] + v[h]
                pair = pairs[f"{n}-{h / 1000:g}"]["samples"][str(index)]
                np.testing.assert_allclose(
                    summed[:, 0] / summed[:, 1], pair["predictions"], atol=2e-10, rtol=0
                )
                passes[h].append(pair["priority"]["passes"])
        output[index] = {
            "grid": grid,
            "passes": passes,
            "bound_meV": float(c / b) ** 0.5,
            "free_mean_bound_meV": float(c / b + (a / (2 * b)) ** 2) ** 0.5,
            "endpoint_weight": float(tail),
            "witness_passes": [check_mixture(counts[n], weights, rows) for n in ATOMS],
        }
    return jsonable(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    base = args.folder
    inputs = {k: sha(base / k) for k in ("beam.json", "interior.json", "inverse.json")}
    interior = json.loads((base / "interior.json").read_bytes())
    inverse = json.loads((base / "inverse.json").read_bytes())
    beam_data = json.loads((base / "beam.json").read_bytes())
    if (
        interior["missing"]
        or len(interior["beams"]) != 34
        or interior["training_target"] != 34
        or beam_data["missing"]
        or beam_data["parent"] != sha(beam.score.OUT)
    ):
        raise ValueError("Incomplete or mismatched replay")
    pairs = beam_data["panels"]
    for k, record in pairs.items():
        root = base / "beam" / ("n" + k.split("-")[0] + "-r40")
        if len(record["files"]) != 226 or any(
            sha(root / p) != h for p, h in record["files"].items()
        ):
            raise ValueError("Beam inputs differ from replay")
    peaks = {c["index"]: c["peak"] for c in inverse["examples"]}
    if any(len(peak) != 18 for peak in peaks.values()):
        raise ValueError("Missing between-energy checks")
    williams, certificates = approach_bounds.replay(base / "live", interior)
    mixtures = scan(base / "beam", interior["measurements"]["54.4"], pairs)
    save(
        args.output,
        {
            "inputs": inputs,
            "mixtures": mixtures,
            "williams": williams,
            "interior_bounds": certificates,
            "peaks": peaks,
            "panels": pairs,
            "interior": interior,
        },
    )


if __name__ == "__main__":
    main()
