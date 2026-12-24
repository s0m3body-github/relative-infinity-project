"""Full three-site Hamiltonian in the bare interaction picture."""

from math import ceil
import numpy as np
from scipy.integrate import DOP853
from scipy.sparse import bmat, csr_matrix, diags, eye, kron

from gravity.quantum_exchange.triangle.full_controller.dynamics import J, OMEGA
from .bounds import coherent_cutoff, padding


def triangle_window(mean, width, duration, harmonic, old_cap=False):
    if old_cap:
        return mean - width, mean + width
    distance, _ = padding(mean, width, duration, harmonic=harmonic)
    # Last initially occupied level is mean+width-1.
    radius = width + distance - 2
    return max(0, mean - radius), mean + radius


def operators(lower_a, lower_b):
    """Resonant and raising-counter operators; all entries in units of J."""
    sites = eye(lower_a.shape[0], format="csr")
    res = bmat(
        [
            [None, sites, lower_b.getH()],
            [sites, None, lower_a.getH()],
            [lower_b, lower_a, None],
        ],
        format="csr",
    )
    # Only nonzero row of the raising-counter operator, on site 3.
    counter = bmat([[lower_b.getH(), lower_a.getH()]], format="csr")
    return res, counter


def triangular(mean, width, phase, kind, low, high, harmonic):
    levels = np.arange(low, high + 1)
    factors = np.sqrt(levels[1:] / mean) if harmonic else np.ones(len(levels) - 1)
    ladder = diags(factors, 1, format="csr")
    unit = eye(len(levels), format="csr")
    res, counter = operators(
        kron(ladder, unit, format="csr"), kron(unit, ladder, format="csr")
    )
    a, b = np.meshgrid(levels - mean, levels - mean, indexing="ij")
    wa = np.maximum(width - abs(a), 0)
    if kind == "fixed":
        packet = wa * (a + b == 0) * np.exp(1j * a * phase)
    elif kind == "locked":
        packet = wa * np.maximum(width - abs(b), 0) * np.exp(-1j * b * phase)
    else:
        raise ValueError("Unknown triangular preparation")
    initial = np.zeros((3, packet.size), complex)
    initial[0] = packet.ravel() / np.linalg.norm(packet)
    return res, counter, initial.ravel()


def coherent(mean, phase, limit):
    # Exact displacement of both free oscillators. The displaced packet is vacuum.
    states = [(a, b) for a in range(limit) for b in range(limit - a)]
    ix = {s: k for k, s in enumerate(states)}
    ladders = []
    for arm, alpha in enumerate((1.0, np.exp(-1j * phase))):
        entries = []
        for k, (a, b) in enumerate(states):
            m = (a, b)[arm]
            if m:
                dest = (a - int(arm == 0), b - int(arm == 1))
                entries.append((ix[dest], k, np.sqrt(m / mean)))
        matrix = eye(len(states), dtype=complex, format="csr") * alpha
        if entries:
            row, col, values = zip(*entries)
            matrix += csr_matrix((values, (row, col)), shape=matrix.shape)
        ladders.append(matrix)
    res, counter = operators(*ladders)
    initial = np.zeros(3 * len(states), complex)
    initial[0] = 1
    return res, counter, initial


def propagate(system, times, rtol=3e-9):
    res, counter, initial = system
    back = counter.getH().tocsr()
    split = 2 * (len(initial) // 3)

    def rhs(t, psi):
        z = np.exp(2j * OMEGA * t)
        result = res @ psi
        result[split:] += z * (counter @ psi[:split])
        result[:split] += z.conjugate() * (back @ psi[split:])
        return -1j * J * result

    solver = DOP853(
        rhs,
        0.0,
        initial,
        float(times[-1]),
        rtol=rtol,
        atol=rtol / (500 * np.sqrt(len(initial))),
    )
    pop = np.empty((len(times), 3))
    pop[0] = (1.0, 0.0, 0.0)
    index = 1
    while solver.status == "running":
        message = solver.step()
        if solver.status == "failed":
            raise RuntimeError(message)
        if index < len(times) and times[index] <= solver.t:
            interpolant = solver.dense_output()
            while index < len(times) and times[index] <= solver.t:
                p = interpolant(times[index]).reshape(3, -1)
                pop[index] = np.sum(abs(p) ** 2, axis=1)
                index += 1
    if index != len(times) or np.max(abs(pop.sum(axis=1) - 1)) > 1e-6:
        raise ArithmeticError("Incomplete integration or excessive norm error")
    return pop


def simulate(mean, width, phase, kind, harmonic, times, old_cap=False, rtol=3e-9):
    duration = ceil(times[-1])
    if kind == "coherent":
        limit, _ = coherent_cutoff(mean, duration)
        system = coherent(mean, phase, limit)
    else:
        low, high = triangle_window(mean, width, duration, harmonic, old_cap)
        system = triangular(mean, width, phase, kind, low, high, harmonic)
    return propagate(system, times, rtol)
