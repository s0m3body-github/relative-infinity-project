"""Forecast off-target readings for the four archived illustrative distributions."""

import argparse
import json
from pathlib import Path
import numpy as np
from ..broadening import pulses
from ..broadening.study import write
from ..pairing import probe
from .archive import integrate
from .design import rule

MID = np.degrees(np.arccos(-0.25))
ANGLES = (0.0, 180.0, MID, -MID, 60.0, -60.0, 90.0, -90.0)
# Indices in the two preparation pulses followed by the 18 QFT pulses.
PLACEMENTS = {"preparation": 1, "interior": 2 + 6, "terminal": 2 + 17}


def readings(ds, full, a, index, spacing=0.54):
    def u(seq):
        return pulses.propagate(*ds, seq, spacing, "center")

    initial = u(full[:index])[:, :, 0]
    gate = u(full[index : index + 1])
    final = u(full[index + 1 :])
    level = full[index][0] + 1
    inside = (np.arange(3) == level).astype(int)
    winding = inside[:, None] - inside[None, :]
    z = []
    for angle in ANGLES:
        phase = np.exp(1j * np.deg2rad(angle) * winding)
        state = (final @ ((gate * phase) @ initial[:, :, None]))[:, :, 0]
        z.append(abs(state[:, a]) ** 2 - abs(state[:, a + 1]) ** 2)
    return np.array(z)


def reconstruct(values, degree):
    pairs = [values[1]]
    if degree == 2:
        pairs.append((values[2] + values[3]) / 2)
    pairs.append((values[4] + values[5]) / 2)
    return sum(float(w) * v for w, v in zip(rule(degree)[1], pairs, strict=True))


def local(ds, spacing):
    z = [
        readings(ds, pulses.PREP["12"] + seq, a, index, spacing)
        for seq, a in ((pulses.A, 1), (pulses.B, 0))
        for index in PLACEMENTS.values()
    ]
    return np.concatenate(z)[None]


def run(order, twins):
    size = len(PLACEMENTS) * len(ANGLES)
    active = np.repeat([1, 0], size)
    mode, spacing = ("window-late", 1.08) if twins else ("window", 0.54)
    grid = integrate(64, order, [mode], active, lambda ds: local(ds, spacing))[0, 0]
    rows = []
    files = (
        [twins / f"twins-{corr}.json" for corr in (0.0, 0.75)]
        if twins
        else [
            Path(probe.__file__).parent / f
            for f in ("paired_ensembles.json", "correlated_ensembles.json")
        ]
    )
    for file in files:
        pair = json.loads(file.read_text())
        corr = pair.get("settings", pair)["correlation"]
        for sign, w in pair["witnesses"].items():
            values = np.einsum("cij,ij->c", grid, probe.mass(w)).reshape(
                2, len(PLACEMENTS), len(ANGLES)
            )
            for place, (a, b) in zip(
                PLACEMENTS, values.transpose(1, 0, 2), strict=True
            ):
                for i, angle in enumerate(ANGLES):
                    rows.append(
                        dict(
                            correlation=corr,
                            witness=sign,
                            placement=place,
                            phase_degrees=angle,
                            A=a[i],
                            B=b[i],
                            gap=a[i] - b[i],
                        )
                    )
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--order", type=int, default=10)
    p.add_argument("--twins", type=Path)
    args = p.parse_args()
    write(args.out, run(args.order, args.twins))
