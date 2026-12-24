"""Bound the ideal carrier fit even for freely chosen conditional frequency laws."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from .. import records
from ..broadening import controls, forecast, line, pulses
from ..broadening.study import PREPARATIONS, write
from .bounds import observations
from .response import ACTIVE, CONTROLS, SCHEDULES, local


def duration(seq, clock, spacing):
    if clock == "center":
        return len(seq) * spacing
    return sum(a * pulses.PI_TIME + spacing for _, a, _ in seq)


def audit(name, clock, spacing, active, nodes=32769):
    other = 1 - active
    p = json.loads(line.CALIBRATION.read_text())
    width = p["free"]["width_MHz"][other]
    mu = p["scan_offset_MHz"][other]
    d = np.linspace(mu - 7 * width, mu + 7 * width, nodes)
    idx = np.flatnonzero(np.array(ACTIVE[:24]) == active)
    vals = []
    densities = forecast.inputs()
    for block in np.array_split(d, int(np.ceil(nodes / 1024))):
        ds = [np.zeros_like(block), np.zeros_like(block)]
        ds[other] = block
        z = local(ds[0][:, None], ds[1][:, None], spacing, clock, densities)
        vals.append(z[:, :, :, 0][:, idx, :])
    all_values = np.concatenate(vals, axis=-1)
    y, b = observations()
    y = y[idx]
    b = b[idx]
    rows = []
    for prep, values in zip(PREPARATIONS, all_values):
        # The coarse optimization finds a separating direction. Its validity is
        # checked separately over the dense grid and the spaces between nodes.
        z = values[:, ::32]
        mat = np.c_[np.r_[z, -z], -np.r_[b, b]]
        res = linprog(
            np.r_[np.zeros(z.shape[1]), 1.0],
            A_ub=mat,
            b_ub=np.r_[y, -y],
            A_eq=np.r_[np.ones(z.shape[1]), 0.0][None, :],
            b_eq=[1.0],
            method="highs-ds",
        )
        if not res.success:
            raise RuntimeError(res.message)
        v = res.ineqlin.marginals[: len(y)] - res.ineqlin.marginals[len(y) :]
        if v @ y - (v @ z).max() < 0:
            v = -v
        v /= abs(v) @ b
        dur = []
        for i in idx:
            s = records.STATES[i // 8]
            tip = list(controls.ANALYZERS.values())[i % 8][1]
            seq = (pulses.PREP[s] if prep == "pulses" else []) + pulses.PLAIN + tip
            dur.append(duration(seq, clock, spacing))
        lipschitz = 2 * np.pi * (abs(v) @ dur)
        center = v @ y - (v @ values).max()
        pad = lipschitz * (d[-1] - d[0]) / (2 * (nodes - 1))
        rows.append(
            dict(
                schedule=name,
                prep=prep,
                active=active,
                grid_fit=res.fun,
                lower=center - pad,
                interpolation_allowance=pad,
                upper=res.fun,
                weights=json.dumps(
                    {CONTROLS[j]: float(q) for j, q in zip(idx, v) if abs(q) > 1e-10}
                ),
            )
        )
    return rows


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(max_workers=5) as pool:
        futures = [pool.submit(audit, *s, a) for s in SCHEDULES for a in (0, 1)]
        rows = [r for f in futures for r in f.result()]
    write(args.out / "carrier.csv", rows)
