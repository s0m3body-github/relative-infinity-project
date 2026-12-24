"""Transfer a fixed Jaynes–Cummings calibration and test six measured population traces."""

import argparse
import csv
from fractions import Fraction
from math import factorial
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize_scalar
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from .extract import HERE, save

SPLIT = 36.0  # MHz, spectroscopic avoided crossing
VIS = 0.80
MAX_N = 64
MAX_MEAN = 18
TIME = np.arange(300)


def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def response(fstar, delta, cutoff=MAX_N, losses=True):
    # Each manifold n has g,n and e,n-1 populations and Re/Im of their coherence.
    # At n=0 only the g population exists. Photon loss can only reduce n.
    g = np.pi * fstar * np.sqrt(np.arange(1, cutoff + 1)) / 1000
    detuning = 2 * np.pi * delta / 1000
    kappa, gamma, decoh = (1 / 1000, 1 / 550, 1 / 100) if losses else (0.0, 0.0, 0.0)
    gen = np.zeros((1 + 4 * cutoff, 1 + 4 * cutoff))
    ground = [0]
    excited = []
    for n in range(1, cutoff + 1):
        a = 1 + 4 * (n - 1)
        b, x, y = a + 1, a + 2, a + 3
        ground.append(a)
        excited.append(b)
        gen[a, y], gen[b, y] = -2 * g[n - 1], 2 * g[n - 1]
        gen[x, y], gen[y, x] = -detuning, detuning
        gen[y, a], gen[y, b] = g[n - 1], -g[n - 1]
        gen[a, a], gen[b, b] = -kappa * n, -kappa * (n - 1) - gamma
        gen[x, x] = gen[y, y] = -decoh - kappa * (n - 0.5)
        gen[ground[n - 1], a] = kappa * n
        gen[ground[n - 1], b] = gamma
        if n > 1:
            gen[b - 4, b] = kappa * (n - 1)
            gen[x - 4, x] = gen[y - 4, y] = kappa * np.sqrt(n * (n - 1))
    trace = np.zeros(len(gen))
    trace[ground + excited] = 1
    assert np.max(abs(trace @ gen)) < 1e-14
    observable = np.zeros(len(gen))
    observable[excited] = 1
    values = expm_multiply(csr_matrix(gen.T), observable, start=0, stop=299, num=300)[
        :, ground
    ]
    assert np.min(values) > -1e-12 and np.max(values) < 1 + 1e-12
    return values


def verify_open_doublet(fstar, delta, computed):
    # Independent three-level density-matrix generator for a single photon with loss.
    # Basis: vacuum, one photon, excited qubit. Column-major vectorization.
    h = np.zeros((3, 3))
    h[1, 1], h[2, 2] = -np.pi * delta / 1000, np.pi * delta / 1000
    h[1, 2] = h[2, 1] = np.pi * fstar / 1000
    eye = np.eye(3)
    generator = -1j * (np.kron(eye, h) - np.kron(h.T, eye))
    for to, src, rate in [
        (0, 1, 1 / 1000),
        (0, 2, 1 / 550),
        (2, 2, 2 * (1 / 100 - 1 / 1100)),
    ]:
        jump = np.zeros((3, 3))
        jump[to, src] = np.sqrt(rate)
        loss = jump.T @ jump
        generator += (
            np.kron(jump, jump) - (np.kron(eye, loss) + np.kron(loss.T, eye)) / 2
        )
    for t in (1, 17, 99, 299):
        assert abs(expm(t * generator)[8, 4] - computed[t, 1]) < 1e-12


def weights(mu, cutoff):
    probs = np.zeros(cutoff + 1)
    probs[0] = np.exp(-mu)
    for n in range(1, cutoff + 1):
        probs[n] = probs[n - 1] * mu / n
    return probs


def calibrate(measured, sector, stop):
    # Fit mean occupation only on the calibration segment; t=0 fixes the readout floor.
    def score(mu):
        prediction = measured[0] + VIS * (
            sector[1 : stop + 1] @ weights(mu, sector.shape[1] - 1)
        )
        return np.mean((prediction - measured[1 : stop + 1]) ** 2)

    # Include endpoints and refine every grid-local minimum to avoid selecting a wrong oscillation.
    grid = np.linspace(0, MAX_MEAN, 181)
    scores = np.array([score(m) for m in grid])
    candidates = [0.0, float(MAX_MEAN)]
    for i in (
        np.flatnonzero((scores[1:-1] < scores[:-2]) & (scores[1:-1] < scores[2:])) + 1
    ):
        fit = minimize_scalar(
            score,
            bounds=(grid[i - 1], grid[i + 1]),
            method="bounded",
            options={"xatol": 1e-10},
        )
        candidates.append(fit.x)
    mu = min(candidates, key=score)
    return mu, measured[0] + VIS * (sector @ weights(mu, sector.shape[1] - 1))


def rms(x):
    return np.sqrt(np.mean(x * x))


def low_frequency_peak(values):
    microseconds = TIME[: len(values)] / 1000  # microseconds, for MHz
    centered = values - np.mean(values)

    def objective(f):
        return -abs(centered @ np.exp(-2j * np.pi * f * microseconds))

    grid = np.arange(25, 50.01, 0.05)
    best = np.argmin([objective(f) for f in grid])
    assert 0 < best < len(grid) - 1
    return minimize_scalar(
        objective, bounds=grid[[best - 1, best + 1]], method="bounded"
    ).x


def run(out, data_dir):
    out.mkdir(parents=True, exist_ok=True)
    first = float(table(HERE.parent / "cavity_peaks.csv")[0]["peak_MHz"])
    delta = np.sqrt(first**2 - SPLIT**2)
    measured = np.array(
        [
            float(row["readout_probability"])
            for row in table(data_dir / "circuit_population.csv")
        ]
    ).reshape(6, -1)
    fock = np.array(
        [
            float(row["readout_probability"])
            for row in table(data_dir / "fock_population.csv")
        ]
    ).reshape(6, 100)
    windows = [("number state 1", 100, low_frequency_peak(fock[0]))]
    for j in (0, 1):
        windows.extend(
            (f"coherent {j + 1}", length, low_frequency_peak(measured[j, :length]))
            for length in (100, 200, 300)
        )
    save(
        out / "window_control.csv",
        ["input", "prefix_samples", "one_photon_band_max_MHz"],
        windows,
    )
    spectra = table(data_dir / "circuit_spectrum.csv")
    f = np.array([float(r["peak_MHz"]) for r in spectra])
    n = np.arange(1, len(f) + 1)
    fixed = np.sqrt(delta**2 + n * SPLIT**2)
    # Use Fig. 3e's n=1 only in the explicitly recalibrated diagnostic.
    recal = np.sqrt(f[0] ** 2 + (n - 1) * SPLIT**2)
    save(
        out / "frequency_transfer.csv",
        [
            "n",
            "measured_MHz",
            "fixed_MHz",
            "measured_minus_fixed_MHz",
            "reset_detuning_MHz",
        ],
        zip(n, f, fixed, f - fixed, recal, strict=True),
    )
    # Conservative tail bound uses e^-mu <= 1, then a geometric ratio bound.
    omitted = Fraction(MAX_MEAN ** (MAX_N + 1), factorial(MAX_N + 1)) / (
        1 - Fraction(MAX_MEAN, MAX_N + 2)
    )
    assert omitted < Fraction(1, 10**8)
    conditional = response(SPLIT, delta)
    verify_open_doublet(SPLIT, delta, conditional)
    closed = response(SPLIT, delta, cutoff=6, losses=False)
    omega = np.sqrt(delta**2 + SPLIT**2 * np.arange(1, 7))
    exact = (SPLIT**2 * np.arange(1, 7) / omega**2) * np.sin(
        TIME[:, None] * np.pi * omega / 1000
    ) ** 2
    assert np.max(abs(exact - closed[:, 1:])) < 2e-12
    result = []
    traces = []
    linearity = []
    for j, data in enumerate(measured, 1):
        for stop in (10, 15, 20):
            mu, pred = calibrate(data, conditional, stop)
            baseline = np.mean(data[: stop + 1])
            # Common scoring interval permits direct comparison of calibration lengths.
            late = TIME >= 21
            result.append(
                (
                    j,
                    stop,
                    mu,
                    data[0],
                    rms((pred - data)[1 : stop + 1]),
                    rms((pred - data)[late]),
                    rms((baseline - data)[late]),
                    rms((pred - data)[TIME >= 100]),
                )
            )
            if stop == 15:
                probs = weights(mu, 6)
                empirical = data[0] + probs[1:] @ (fock - fock[:, [0]])
                keep = slice(21, 100)
                linearity.append(
                    (
                        j,
                        mu,
                        1 - probs.sum(),
                        rms((empirical - data[:100])[keep]),
                        rms((pred - data)[keep]),
                        rms((baseline - data)[keep]),
                    )
                )
                traces.extend(
                    (j, t, v, p) for t, v, p in zip(TIME, data, pred, strict=True)
                )
    save(
        out / "number_state_mixture.csv",
        [
            "trace",
            "mean_from_first_15ns",
            "missing_weight_above_six",
            "mixture_21_99_RMSE",
            "fixed_model_21_99_RMSE",
            "constant_21_99_RMSE",
        ],
        linearity,
    )
    save(
        out / "trace_scores.csv",
        [
            "trace",
            "last_training_ns",
            "fitted_mean_photons",
            "readout_at_zero",
            "training_RMSE",
            "heldout_21_299_RMSE",
            "training_mean_heldout_RMSE",
            "late_100_299_RMSE",
        ],
        result,
    )
    save(
        out / "population_transfer.csv",
        ["trace", "nominal_ns", "observed", "fixed_rate_prediction"],
        traces,
    )
    print(
        "Spectral RMS, fixed all and reset on held n=2..11 (MHz):",
        rms(f - fixed),
        rms((f - recal)[1:]),
    )
    print("Absolute bound on omitted population:", float(omitted))
    print("15 ns calibration (trace, mean photons, held-out RMSE, constant control):")
    for r in result:
        if r[1] == 15:
            print(r[0], *(round(r[k], 4) for k in (2, 5, 6)))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--data", type=Path, default=HERE / "data")
    args = p.parse_args()
    run(args.out, args.data)
