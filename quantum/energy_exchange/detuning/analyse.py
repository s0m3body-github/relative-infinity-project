"""Compare independent photon settings and detunings using single-setting calibrations."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent


def observed(t, traces):
    """Free frequency and phase per trace with published envelope and a drifting mean."""
    env = np.exp(-t / 1500.0)

    def basis(freq):
        ph = 2 * np.pi * freq * t / 1000
        return np.column_stack(
            (np.ones_like(t), t / 1000, env * np.cos(ph), env * np.sin(ph))
        )

    grid = np.arange(5, 45.01, 0.25)
    q = np.array([np.linalg.qr(basis(f))[0].T for f in grid])
    candidates = np.sum((q @ traces.T) ** 2, axis=1).argmax(0)
    result = []
    for trace, idx in zip(traces, candidates, strict=True):
        assert 0 < idx < len(grid) - 1

        def resid(freq, trace=trace):
            a = basis(freq)
            diff = trace - a @ np.linalg.lstsq(a, trace, rcond=None)[0]
            return diff @ diff

        f = minimize_scalar(
            resid, bounds=(grid[idx - 1], grid[idx + 1]), method="bounded"
        ).x
        coeff = np.linalg.lstsq(basis(f), trace, rcond=None)[0]
        result.append((f, 2 * np.hypot(*coeff[-2:])))
    return np.array(result)


def rms(x):
    return np.sqrt(np.mean(x * x))


def run(data, out):
    out.mkdir(parents=True, exist_ok=True)
    n, pulse = np.loadtxt(data / "swap_times.csv", delimiter=",", skiprows=1).T
    pred = pulse[0] / np.sqrt(n)
    np.savetxt(
        out / "photon_transfer.csv",
        np.c_[n, pulse, pred, pulse - pred],
        fmt=["%d", "%.4f", "%.4f", "%.4f"],
        delimiter=",",
        header="n,observed_ns,predicted_ns,observed_minus_predicted_ns",
        comments="",
    )
    tcut, scope = np.loadtxt(data / "scope_cut.csv", delimiter=",", skiprows=1).T
    base = np.median(scope[:40])
    plateau = np.median(scope[200:1000])
    normalized = (scope - base) / (plateau - base)

    def cross(level):
        i = np.flatnonzero(
            (tcut[:-1] > 50) & (normalized[:-1] < level) & (normalized[1:] >= level)
        )[0]
        return tcut[i] + (level - normalized[i]) / (normalized[i + 1] - normalized[i])

    ten, ninety = cross(0.1), cross(0.9)
    print(
        "2009 held-out RMSE, max |residual| (ns)",
        rms(pulse[1:] - pred[1:]),
        max(abs(pulse[1:] - pred[1:])),
    )
    print(
        "2024 scope excursion MHz and extracted rise ns", plateau - base, ninety - ten
    )
    a = np.loadtxt(data / "swap_counts.csv", delimiter=",", skiprows=1)
    x = np.unique(a[:, 0]).round(4)
    t = np.unique(a[:, 1])
    block = a[:, 2:].reshape(len(x), len(t), 10)
    assert block.shape == (73, 50, 10) and max(t) == 396
    mask = (x >= 0.40) & (x <= 0.55)
    det = np.interp(x, [0.40, 0.47, 0.55], [-20, 0, 20])
    ref = np.flatnonzero(x == 0.47).item()
    obs = observed(t, block.sum(-1) / 2000)
    jk = np.array(
        [observed(t, (block.sum(-1) - block[:, :, i]) / 1800) for i in range(10)]
    )
    se = np.sqrt(9 * np.mean((jk - jk.mean(0)) ** 2, axis=0))

    def predictions(obs):
        f0, vis = obs[ref]
        f = np.hypot(f0, det)
        return np.c_[f, vis * (f0 / f) ** 2]

    model = predictions(obs)
    test = mask & (x != 0.47)
    from_rate = obs[ref, 1] * (obs[ref, 0] / obs[:, 0]) ** 2
    residuals = obs - model
    alt = np.hypot(obs[ref, 0], (x - 0.475) * 40 / 0.15)
    with (out / "chevron_transfer.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(
            [
                "setting",
                "nominal_detuning_MHz",
                "fit_rate_MHz",
                "block_SE_MHz",
                "prediction_MHz",
                "fit_contrast",
                "block_SE_contrast",
                "prediction_contrast",
                "contrast_from_measured_rate",
            ]
        )
        for i in np.flatnonzero(mask):
            writer.writerow(
                [
                    x[i],
                    *(
                        f"{v:.6f}"
                        for v in [
                            det[i],
                            obs[i, 0],
                            se[i, 0],
                            model[i, 0],
                            obs[i, 1],
                            se[i, 1],
                            model[i, 1],
                            from_rate[i],
                        ]
                    ),
                ]
            )
    print("Central frequency MHz, contrast", obs[ref], "block SE", se[ref])
    print(
        "Held-out settings",
        test.sum(),
        "frequency, contrast RMS",
        np.sqrt(np.mean(residuals[test] ** 2, axis=0)),
    )
    print(
        "Constant control frequency, contrast RMS",
        np.sqrt(np.mean((obs[test] - obs[ref]) ** 2, axis=0)),
    )
    print("Contrast RMS using measured rates", rms((obs[:, 1] - from_rate)[test]))
    print("Straight endpoint mapping frequency RMS", rms((obs[:, 0] - alt)[test]))
    for s in (0.40, 0.47, 0.55):
        i = np.flatnonzero(x == s).item()
        print("tick", s, "observed", obs[i], "predicted", model[i])
    half = np.array(
        [
            observed(t, block[:, :, sl].sum(-1) / 1000)
            for sl in (slice(0, 5), slice(5, 10))
        ]
    )
    for m in half:
        print(
            "First/last 1000 frequency and contrast RMS",
            np.sqrt(np.mean(((m - predictions(m))[test]) ** 2, axis=0)),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=HERE / "data")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    run(args.data, args.out)
