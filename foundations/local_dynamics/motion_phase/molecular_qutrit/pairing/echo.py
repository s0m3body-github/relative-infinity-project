"""Reconstruct the full experimental cross echo for two frequency pairings."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from ..broadening import cross_echo, line, thermal
from ..broadening.study import write
from .indistinguishable import pulse_profile
from .response import grid
from .probe import mass


def run(obj, out):
    plus, minus = [mass(obj["witnesses"][s]) for s in ("plus", "minus")]
    n = len(plus)
    p = json.loads(line.CALIBRATION.read_text())
    d, w, _, idx = grid(
        n,
        14,
        p["scan_offset_MHz"][1],
        p["free"]["width_MHz"][1],
        p["free"]["origin_us"][1],
        1,
    )
    select = pulse_profile(n, 0.0, 0.36, 0.5)
    counts = np.diff(np.r_[idx, len(d)])
    spectral = [
        (np.repeat(select @ m, counts) * w * thermal.kernel(d)) for m in (plus, minus)
    ]
    t, raw = cross_echo.trace()
    even = np.arange(len(t)) % 2 == 0
    tail = (t > 6) & even
    base = raw[tail].mean()
    z = raw - base
    scale = abs(z[even]).max()
    z = z / scale
    floor = np.mean(abs(z[tail]) ** 2) ** 0.5
    basis = np.exp(2j * np.pi * t[:, None] * d)
    fit = even & (t <= 5)
    traces = [
        dict(time_us=v, real=x.real, imag=x.imag, training_even=bool(e))
        for v, x, e in zip(t, z, even)
    ]
    result = []
    for mode in ("magnitude", "complex", "conjugate"):
        measured = abs(z) if mode == "magnitude" else z

        def predict(params, spec):
            wave = basis @ (spec * np.exp(-2j * np.pi * d * params[0]))
            if mode == "magnitude":
                return np.hypot(abs(wave) * params[1], floor)
            if mode == "conjugate":
                wave = wave.conj()
            return wave * (params[1] + 1j * params[2])

        def objective(params):
            return np.ascontiguousarray(
                (predict(params, spectral[0]) - measured)[fit]
            ).view(float)

        initial, bounds = (
            ([2.7, 3.0], ([1.0, 0.0], [4.0, 20.0]))
            if mode == "magnitude"
            else ([2.7, -3.0, -1.0], ([1.0, -20.0, -20.0], [4.0, 20.0, 20.0]))
        )
        par = least_squares(objective, initial, bounds=bounds).x
        a, b = [predict(par, f) for f in spectral]
        errors = abs(a - measured) ** 2
        scores = {
            label: float(np.mean(errors[mask]) ** 0.5)
            for label, mask in (
                ("early_odd", (t <= 5) & ~even),
                ("all_odd", ~even),
                ("late_odd", (t > 5) & ~even),
                ("all_samples", np.ones(len(t), bool)),
            )
        }
        result.append(
            dict(
                mode=mode,
                origin=par[0],
                gain_real=par[1],
                gain_imag=par[2] if len(par) > 2 else 0.0,
                max_pair_difference=max(abs(a - b)),
                **scores
            )
        )
        for row, v in zip(traces, a):
            row[mode + "_real"] = v.real
            if mode != "magnitude":
                row[mode + "_imag"] = v.imag
    write(out / "echo_scores.csv", result)
    write(out / "echo_trace.csv", traces)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--pair", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    for row in run(json.loads(args.pair.read_text()), args.out):
        print(row)
