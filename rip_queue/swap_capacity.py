"""Test four material clock rates against detuned, shot-resolved exchange waveforms."""

import sys

import numpy as np
from scipy.optimize import least_squares

from quantum.energy_exchange.detuning.analyse import HERE
from quantum.energy_exchange.phase_current.analyse import fit_swap

from .science import evidence, verdict

laws = ("population", "current", "inphase", "signed")


def harmonics(v, law):
    # f(theta) = c0 + c1 cos(theta) + c2 cos(2 theta) + s1 sin(theta).
    if law == "current":
        return v / 2, 0.0, -v / 2, 0.0
    if law == "inphase":
        h = v * (1 - v)
        return 1.5 * h, -2 * h, h / 2, 0.0
    if law == "population":
        return 2 * v - 1.5 * v * v, 2 * v * (v - 1), -v * v / 2, 0.0
    if law == "signed":
        return 0.0, 0.0, 0.0, np.sqrt(v)
    raise ValueError(law)


def elapsed(theta, v, law, k):
    a, b, c, d = harmonics(v, law)
    return (1 + k * a) * theta + k * (
        b * np.sin(theta) + c * np.sin(2 * theta) / 2 + d * (1 - np.cos(theta))
    )


def advance(phase, v, law, k):
    a, b, c, d = harmonics(v, law)
    theta = phase / (1 + k * a)
    # Safeguard Newton for large phase offsets and the signed-flow hypothesis.
    span = k * (abs(b) + abs(c) / 2 + 2 * abs(d)) / (1 + k * a) + 1e-12
    low, high = theta - span, theta + span
    for _ in range(60):
        err = elapsed(theta, v, law, k) - phase
        if np.max(abs(err)) < 1e-12:
            return theta
        low = np.where(err < 0, theta, low)
        high = np.where(err > 0, theta, high)
        nxt = theta - err / (
            1 + k * (a + b * np.cos(theta) + c * np.cos(2 * theta) + d * np.sin(theta))
        )
        theta = np.where((nxt >= low) & (nxt <= high), nxt, (low + high) / 2)
    raise ArithmeticError("Unresolved clock phase")


def run(law, k, split, calibration):
    data = np.loadtxt(HERE / "data/swap_counts.csv", delimiter=",", skiprows=1)
    settings = np.unique(data[:, 0]).round(4)
    t = np.unique(data[:, 1])
    blocks = data[:, 2:].reshape(len(settings), len(t), 10) / 200.0
    if not (
        np.allclose(
            data[:, 0].reshape(len(settings), len(t)), settings[:, None], atol=1e-7
        )
        and np.array_equal(
            data[:, 1].reshape(len(settings), len(t)),
            np.broadcast_to(t, blocks.shape[:2]),
        )
    ):
        raise ValueError("Unexpected shot table ordering")
    train = np.arange(len(t)) % 2 == 0 if split == "interleaved" else t <= 196
    cal = blocks[:, :, :5].mean(axis=-1)
    centre = 0.47 if calibration == "nominal" else 0.475
    anchor = settings.tolist().index(centre)
    tcal = t[train]
    start = fit_swap(tcal, cal[anchor, train], 0.0)
    mean = 1 + k * harmonics(1.0, law)[0]

    def trace(time, f0, det, delay):
        freq = np.hypot(f0, det)
        v = (f0 / freq) ** 2
        theta = advance(2 * np.pi * freq * (time + delay) / 1000, v, law, k)
        return v * np.exp(-time / 1500) * np.cos(theta)

    def resonant(par):
        b, d, a, f, delay = par
        return b + d * tcal / 1000 + a * trace(tcal, f, 0.0, delay) - cal[anchor, train]

    freq = start[3]
    delay = (start[4] + np.pi) % (2 * np.pi) - np.pi
    initial = [*start[:3], freq * mean, 1000 * delay / (2 * np.pi * freq)]
    fit = least_squares(
        resonant,
        initial,
        bounds=(
            [-np.inf, -np.inf, 0.0, 5 * mean, -150],
            [np.inf, np.inf, np.inf, 25 * mean, 150],
        ),
    )
    if not fit.success:
        raise ArithmeticError(fit.message)
    _, _, amp, f0, delay = fit.x
    # The anchor alone fixes gain, coupling and time origin. A per-setting
    # offset and drift are calibrated on disjoint times and shot blocks.
    delay = (delay + 500 * mean / f0) % (1000 * mean / f0) - 500 * mean / f0
    rows = []
    for i, x in enumerate(settings):
        if not 0.40 <= x <= 0.55 or i == anchor:
            continue
        det = float(
            np.interp(x, [0.40, 0.47, 0.55], [-20, 0, 20])
            if calibration == "nominal"
            else (x - centre) * 40 / 0.15
        )
        signal = amp * trace(t, f0, det, delay)
        design = np.column_stack([np.ones(len(t)), t / 1000])
        bg = np.linalg.lstsq(design[train], cal[i, train] - signal[train], rcond=None)[
            0
        ]
        pred = signal + design @ bg
        residual = pred[~train, None] - blocks[i, ~train, 5:]
        rows.append(
            {
                "setting": x,
                "detuning_MHz": det,
                "time_ns": t[~train].tolist(),
                "forecast": pred[~train].tolist(),
                "signed_residual": residual.mean(axis=1).tolist(),
                "mse_by_block": (residual**2).mean(axis=0).tolist(),
            }
        )
    return {
        "law": law,
        "k": k,
        "split": split,
        "calibration": calibration,
        "anchor": centre,
        "coupling_MHz": f0,
        "delay_ns": delay,
        "anchor_training_rms": float(np.sqrt(np.mean(fit.fun**2))),
        "block_mse": np.mean([r["mse_by_block"] for r in rows], axis=0).tolist(),
        "rows": rows,
    }


if __name__ == "__main__":
    law, k, split, cal = sys.argv[1:]
    evidence("swap-capacity", run(law, float(k), split, cal))
    verdict("diagnostic")
