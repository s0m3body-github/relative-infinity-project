"""Driven NV electronic spin with unresolved nitrogen projections. Times in microseconds."""

import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares
from scipy.stats import qmc

SPIN = np.array([1.0, 0.0, -1.0])
SX = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]]) / np.sqrt(2)
DM = SPIN[:, None] - SPIN
DEPHASE = -np.pi * DM.ravel() ** 2
PULSE = 0.044
# Positive detuning represents its sign symmetry for these population measurements.
BOUNDS = np.array([[0.0, 10.0], [0.0, 10.0], [0.0, 5.0], [1.5, 3.5], [0.01, 1.0]])
FIXED = {
    "spin": {},
    "ramsey_only": {},
    "zero_detuning": {2: 0.0},
    "coherent": {4: 0.0},
    "resonant_coherent": {2: 0.0, 4: 0.0},
    "one_sector": {3: 0.0},
}


def populations(params, driven, waits):
    """Return transition probability. Ramsey pulses are coherent as in the source."""
    omega, field, offset, hyperfine, decay = params
    rabi = np.zeros(len(driven))
    ramsey = np.zeros(len(waits))
    for nuclear in (-1, 0, 1):
        diagonal = offset * SPIN**2 + (field + nuclear * hyperfine) * SPIN
        h = 2 * np.pi * (np.diag(diagonal) + omega * SX)
        if len(driven):
            if decay == 0:
                energies, modes = np.linalg.eigh(h)
                amplitude = np.exp(-1j * np.outer(driven, energies)) @ modes[1] ** 2
                rabi += abs(amplitude) ** 2
            else:
                generator = -1j * (np.kron(h, np.eye(3)) - np.kron(np.eye(3), h))
                generator += np.diag(decay * DEPHASE)
                values, vectors = np.linalg.eig(generator)
                weights = vectors[4] * np.linalg.solve(vectors, np.eye(9)[:, 4])
                rabi += (np.exp(np.outer(driven, values)) @ weights).real
        if len(waits):
            column = expm(-1j * PULSE * h)[:, 1]
            # Both pulses have the same phase, so the two path amplitudes multiply.
            paths = column**2
            weights = np.outer(paths, paths.conj()).ravel()
            phase = -2j * np.pi * (diagonal[:, None] - diagonal).ravel()
            ramsey += (np.exp(np.outer(waits, phase + decay * DEPHASE)) @ weights).real
    return 1 - rabi / 3, 1 - ramsey / 3


def normalized(counts):
    bright, dark, signal = np.asarray(counts, dtype=float).T
    contrast = bright - dark
    if np.any(contrast <= 0):
        raise ValueError("Aggregate references have nonpositive contrast")
    x = (bright - signal) / contrast
    se = np.sqrt(signal + (1 - x) ** 2 * bright + x**2 * dark) / contrast
    return x, se


def fit(kind, driven_counts, ramsey_counts, start=None):
    """Accept only the calibration counts. Rank starts using training residuals."""
    if len(driven_counts) != 50 or len(ramsey_counts) != 200:
        raise ValueError(
            "Calibration requires only the first 50 driven points and 200 waits"
        )
    driven = np.arange(1, 51) * 0.008
    if kind == "ramsey_only":
        driven = np.array([])
        r, rs = np.array([]), np.array([])
    else:
        r, rs = normalized(driven_counts)
    waits = np.arange(1, 201) * 0.01
    w, ws = normalized(ramsey_counts)
    free = [i for i in range(5) if i not in FIXED[kind]]
    lo, hi = BOUNDS[free].T

    def unpack(x):
        full = np.zeros(5)
        full[free] = x
        for index, value in FIXED[kind].items():
            full[index] = value
        return full

    def residual(x):
        fr, fw = populations(unpack(x), driven, waits)
        return np.r_[(fr - r) / rs, (fw - w) / ws]

    if start is None:
        grid = qmc.Sobol(len(free), scramble=True, seed=1907).random_base2(10)
        seeds = lo + grid * (hi - lo)
        losses = [np.sum(residual(x) ** 2) for x in seeds]
        starts = seeds[np.argsort(losses)[:12]]
    else:
        starts = [np.asarray(start)[free]]
    fits = [least_squares(residual, x, bounds=(lo, hi), max_nfev=240) for x in starts]
    best = min(fits, key=lambda fit: fit.cost)
    if not best.success:
        raise RuntimeError(best.message)
    cov = np.zeros((5, 5))
    cov[np.ix_(free, free)] = np.linalg.pinv(best.jac.T @ best.jac)
    return unpack(best.x), 2 * best.cost, cov
