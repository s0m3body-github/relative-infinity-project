"""Calculate the second pulse from the first-pulse conditional density matrices."""

import numpy as np
from scipy.linalg import expm

from .model import SPIN, SX


def half_state(params, time, nitrogen):
    omega, field, offset, hyperfine, decay = params
    h = (
        2
        * np.pi
        * (
            omega * SX
            + np.diag(offset * SPIN**2 + (field + nitrogen * hyperfine) * SPIN)
        )
    )
    sz = np.diag(SPIN)
    eye = np.eye(3)
    comm = np.kron(h, eye) - np.kron(eye, h.T)
    dissipator = np.kron(sz, sz) - (np.kron(sz @ sz, eye) + np.kron(eye, sz @ sz)) / 2
    return expm(time * (-1j * comm + 2 * np.pi * decay * dissipator))[:, 4].reshape(
        3, 3
    )


def parts(rho):
    mixed = 1 - np.trace(rho @ rho).real
    phase = 4 * np.sum(np.triu(rho.imag, k=1) ** 2)
    return np.array([mixed, phase])


def forecast(params, times):
    terms = []
    for t in times:
        states = [half_state(params, t, n) for n in (-1, 0, 1)]
        contributions = np.mean([parts(rho) for rho in states], axis=0)
        pooled = sum(parts(np.mean(states, axis=0)))
        terms.append([*contributions, pooled])
    return np.array(terms)
