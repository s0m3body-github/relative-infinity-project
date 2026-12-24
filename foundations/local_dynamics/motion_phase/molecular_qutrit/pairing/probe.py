"""Reweight an explicit pair of crystals for a prospective frequency-selective pulse."""

import argparse
import json
from pathlib import Path
import numpy as np
from ..broadening import line
from ..broadening.study import write
from .indistinguishable import pulse_profile
from .response import grid


def mass(witness):
    n = witness["n"]
    arr = np.full((n, n), witness.get("background", 0.0) / n**2)
    for i, j, w in witness["entries"]:
        arr[i, j] += w
    return arr


def kernels(n, frequencies=(-0.5, -0.25, 0.0, 0.25, 0.5)):
    p = json.loads(line.CALIBRATION.read_text())
    d, w, _, idx = grid(
        n,
        14,
        p["scan_offset_MHz"][1],
        p["free"]["width_MHz"][1],
        p["free"]["origin_us"][1],
        1,
    )
    rows = []
    for protocol, pi_time, angle, offsets in (
        ("archived half pulse", 0.36, 0.5, [0.0]),
        ("selective pi pulse", 5.0, 1, frequencies),
    ):
        for exc in offsets:
            pump = pulse_profile(n, exc, pi_time, angle)
            for det in frequencies:
                acceptance = np.exp(-0.5 * ((d - det) / 0.10) ** 2)
                gate = np.add.reduceat(w * acceptance, idx)
                rows.append(
                    (
                        dict(protocol=protocol, pump_MHz=exc, probe_MHz=det),
                        np.outer(pump, gate) / gate.mean(),
                    )
                )
    return rows


def probe(matrices):
    rows = []
    for info, observable in kernels(len(matrices[0])):
        a, b = [np.sum(m * observable) for m in matrices]
        rows.append(dict(**info, plus=a, minus=b, difference=a - b))
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pair", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    pair = json.loads(args.pair.read_text())["witnesses"]
    rows = probe([mass(pair[k]) for k in ("plus", "minus")])
    write(args.out, rows)
    print(max(rows, key=lambda r: abs(r["difference"])))
