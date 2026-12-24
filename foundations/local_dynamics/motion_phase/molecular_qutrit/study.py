"""Phase forecasts, independently propagated Fourier inputs, and route discrepancies."""

import argparse
import csv
from math import sqrt
from pathlib import Path
from statistics import mean

from . import completion
from .records import PAIRS, STATES, calibrated, components, folder
from .uncertainty import (
    bands,
    distance_limits,
    duplicated_distance_floor,
    shared,
    target_status,
)


def fourier(rows, state):
    rec = rows[folder(state, "initial")]
    p, z = components({k: mean(v) for k, v in rec.items()}, "initial")
    # The authors' preparation reconstruction sets unmeasured input coherences to zero.
    matrix = [[0j] * 3 for _ in range(3)]
    for i in range(3):
        matrix[i][i] = float(p[i])
    for (i, j), v in z.items():
        matrix[i][j] = complex(*v)
        matrix[j][i] = matrix[i][j].conjugate()
    roots = (1, complex(-0.5, sqrt(3) / 2), complex(-0.5, -sqrt(3) / 2))
    return {
        (i, j): sum(
            matrix[k][l] * roots[(i * k - j * l) % 3]
            for k in range(3)
            for l in range(3)
        )
        / 3
        for i, j in PAIRS
    }


def forecasts(rows):
    for state, source, pair, disk, y in completion.central(rows):
        if disk.radius2 is None:
            inside = "invalid donor"
        elif completion.distance2(disk.center, y) <= disk.radius2:
            inside = "inside"
        else:
            inside = "outside"
        other = {"A": "B", "B": "A", "plain": "plain"}[source]
        repeat = target_status(
            bands(rows, state, source), bands(rows, state, other), pair
        )
        reference = fourier(rows, state)[pair]
        yield dict(
            state=state,
            source=source,
            pair="".join(map(str, pair)),
            measured_re=float(y[0]),
            measured_im=float(y[1]),
            predicted_re=float(disk.center[0]),
            predicted_im=float(disk.center[1]),
            radius=None if disk.radius2 is None else sqrt(disk.radius2),
            distance=sqrt(completion.distance2(disk.center, y)),
            membership=inside,
            repeat_test=repeat,
            fourier_re=reference.real,
            fourier_im=reference.imag,
        )


def score(records, method):
    return sqrt(
        mean(
            (r[f"{method}_{t}"] - r[f"measured_{t}"]) ** 2
            for r in records
            for t in ("re", "im")
        )
    )


def report(out=None):
    rows = calibrated()
    records = list(forecasts(rows))
    for route in ("A", "B", "plain"):
        block = [r for r in records if r["source"] == route]
        zero = sqrt(mean(r[f"measured_{t}"] ** 2 for r in block for t in ("re", "im")))
        print(
            f"{route}: {len(block)} complex targets; component RMS disk center "
            f"{score(block,'predicted'):.5f}, Fourier {score(block,'fourier'):.5f}, zero {zero:.5f}"
        )
    for state in STATES:
        a, b = [bands(rows, state, r)[0] for r in ("A", "B")]
        lower, upper = distance_limits(a, b)
        print(
            f"{state}: central trace-distance range {float(lower):.4f} to "
            + ("undefined" if upper is None else f"{float(upper):.4f}")
        )
        floor = duplicated_distance_floor(rows, state)
        print(f"  lower bound from 30 duplicated means: {float(floor):.5f}")
        for k, (v, w, e) in enumerate(shared(rows, state)):
            if abs(v - w) > e:
                print(f"  shared observable {k}: {float(v-w):+.4f} ± {float(e):.4f}")
    if out:
        out.mkdir(parents=True, exist_ok=True)
        with (out / "forecasts.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=records[0].keys())
            writer.writeheader()
            writer.writerows(records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    report(parser.parse_args().out)
