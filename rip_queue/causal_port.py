"""Lossless couplers and finite records for the incident propagation modes."""

from dataclasses import dataclass
import numpy as np
from . import two_source as ts

WIDTHS = (0.02, 0.05, 0.25)
# 4 times the first positive solution of (sin(x)/x)^2 = 1/2.
LOBE = 5.56622951300604


@dataclass
class Port:
    b: np.ndarray
    unitary: np.ndarray

    def __post_init__(self):
        n = len(self.b)
        self.prompt = self.unitary[:n, :n] @ self.b
        self.C = self.unitary[:n, n:]
        self.f = self.unitary[n:, :n] @ self.b
        self.A = self.unitary[n:, n:]

    def steady(self):
        return np.linalg.solve(np.eye(len(self.A)) - self.A, self.f)

    def stationary(self):
        return self.prompt + self.C @ self.steady()

    def dwell(self):
        return float(np.linalg.norm(self.steady()) ** 2)


def port(b, o, phi, rate, active):
    """Couple external states to active paths and close the remaining paths instantly."""
    n, m = o.shape
    if rate < 0 or active < 1 or active > m or len(phi) != m or len(b) != n:
        raise ValueError("Invalid line or strength")
    power = (abs(o) ** 2).sum(axis=0)
    B = o * np.sqrt(np.where(power > 1.0e-20, rate / (16 + rate * power), 0.0))
    K = np.linalg.inv(np.eye(m) + B.conj().T @ B)
    T = 2 * B @ K
    U = np.block([[np.eye(n) - T @ B.conj().T, -T], [T.conj().T, 2 * K - np.eye(m)]])
    U[:, n:] *= np.exp(2j * np.array(phi))
    if m > active:
        a = n + active
        U = U[:a, :a] + U[:a, a:] @ np.linalg.solve(
            np.eye(m - active) - U[a:, a:], U[a:, :a]
        )
    return Port(b, U)


def block(M, n):
    """Return M^n and the Gram matrix of the first n iterates starting at e0."""
    p = np.eye(len(M), dtype=complex)
    g = np.zeros_like(M, dtype=complex)
    q = np.zeros_like(g)
    q[0, 0] = 1.0
    while n:
        if n & 1:
            g += p @ q @ p.conj().T
            p = p @ M
        n >>= 1
        if n:
            q = q + M @ q @ M.conj().T
            M = M @ M
    return p, g


def record(A, f, duration, limit=1.0e-13):
    """Total Gram of [incident, circulating] for a unit-energy rectangular pulse."""
    if duration <= 0 or not np.isfinite(duration) or limit <= 0:
        raise ValueError("Invalid duration or tolerance")
    n = int(duration)
    part = duration - n
    M = np.zeros((len(f) + 1,) * 2, complex)
    M[0, 0] = 1.0
    M[1:, 0] = f
    M[1:, 1:] = A
    p, g = block(M, n)
    x = p[1:, 0]
    z = A @ x + f
    g += part * np.outer(p[:, 0], p[:, 0].conj())
    tail = (1 - part) * np.outer(x, x.conj()) + part * np.outer(z, z.conj())

    def residual(P):
        return float(
            (
                (1 - part) * np.linalg.norm(P @ x) ** 2
                + part * np.linalg.norm(P @ z) ** 2
            )
            / duration
        )

    P = A.copy()
    stored = float(np.trace(tail).real / duration)
    for k in range(56):
        rem = residual(P)
        if rem <= limit:
            break
        tail = tail + P @ tail @ P.conj().T
        P = P @ P
    else:
        raise ArithmeticError("Unresolved ringdown")
    g[1:, 1:] += tail
    g = (g + g.conj().T) / (2 * duration)
    return g, dict(stored=stored, remaining=rem, rounds=2**k, duration=duration)
