"""Autonomous finite-register evolution and an independent driven-site reference."""

from fractions import Fraction
from math import factorial, pi

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import coo_matrix, diags
from scipy.special import jv

from gravity.quantum_exchange.triangle.registers import transitions


OMEGA = 2 * pi * 0.035  # radians/ns per bare quantum
J = 2 * pi * 0.002  # hopping energy / hbar, radians/ns
DT = Fraction(1400, 663)


class Circuit:
    def __init__(self, n, *, resonant=False, band=None):
        if type(n) is not int or n < 1:
            raise ValueError("Positive integer packet width required")
        self.n = n
        cap = 2 * n
        states = [
            (s, a, b)
            for s in (1, 2, 3)
            for a in range(cap + 1)
            for b in range(cap + 1)
            if band is None
            or (
                abs(a + b + (s == 3) - cap) <= 2 * band
                and (a + b + (s == 3) - cap) % 2 == 0
            )
        ]
        ix = {v: i for i, v in enumerate(states)}
        self.site, self.a, self.b = np.asarray(states).T
        self.bare = self.a + self.b + (self.site == 3)
        groups = [[] for _ in range(5)]  # direct, resonant A/B, counter A/B
        for i, v in enumerate(states):
            for counter in (False,) if resonant else (False, True):
                for dest in transitions(v, cap, counter=counter):
                    k = ix.get(dest, -1)
                    if k <= i:
                        continue
                    group = 0 if dest[0] != 3 else 1 + int(v[0] == 1) + 2 * counter
                    groups[group].append((i, k))
        self.edges = [np.array(g, dtype=int).reshape(-1, 2).T for g in groups]
        left, right = np.concatenate(self.edges, axis=1)
        hop = coo_matrix(
            (np.full(2 * len(left), J), (np.r_[left, right], np.r_[right, left])),
            shape=(len(states), len(states)),
        ).tocsr()
        self.bare_span = int(np.ptp(self.bare))
        center = (max(self.bare) + min(self.bare)) / 2
        diag = (self.bare - center) * OMEGA
        self.radius = max(abs(diag)) + 4 * J
        self.matrix = (diags(diag) + hop) / self.radius

    def packet(self, phase, kind, common=0.0):
        n = self.n
        wa = n - np.abs(self.a - n)
        wb = n - np.abs(self.b - n)
        if kind == "fixed":
            psi = (
                (self.site == 1)
                * (self.a + self.b == 2 * n)
                * wa
                * np.exp(1j * self.a * phase)
            )
        elif kind == "locked":
            if len(self.site) != 3 * (2 * n + 1) ** 2:
                raise ValueError("Locked packets occupy multiple bare sectors")
            psi = (
                (self.site == 1)
                * wa
                * wb
                * np.exp(1j * (common * (self.a + self.b) - phase * self.b))
            )
        else:
            raise ValueError("Unknown preparation")
        return psi / np.linalg.norm(psi)

    def record(self, psi):
        weights = abs(psi) ** 2
        pop = np.bincount(self.site, weights, minlength=4)[1:]
        # Center each register on its preparation energy. Units are epsilon.
        a = weights @ (self.a - self.n)
        b = weights @ (self.b - self.n)
        ed = [2 * J / OMEGA * np.vdot(psi[i], psi[k]).real for i, k in self.edges]
        direct, ra, rb, ca, cb = ed
        # Each side owns half the corresponding crossing bond.
        received_site = pop[2] + direct + (ra + rb + ca + cb) / 2
        received_a = a + (ra + ca) / 2
        received_b = b + (rb + cb) / 2
        return [
            *pop,
            a,
            b,
            direct + ra + rb,
            ca + cb,
            received_site,
            received_a,
            received_b,
        ]

    def evolve(self, psi, dt, steps):
        dt = Fraction(dt)
        if dt <= 0 or steps < 0:
            raise ValueError(
                "A positive time step and nonnegative step count are required"
            )
        z = self.radius * float(dt)
        # pi < 22/7, half the bare span and at most four hops in each row.
        u = Fraction(22, 7000) * (Fraction(35 * self.bare_span, 2) + 8) * dt
        p = max(2, int(u))
        while 2 * u ** (p + 1) / factorial(p + 1) / (1 - u / (p + 2)) > Fraction(
            1, 10**15
        ):
            p += 1
        coef = jv(np.arange(p + 1), z) * (-1j) ** np.arange(p + 1)
        coef[1:] *= 2
        records = [self.record(psi)]
        for _ in range(steps):
            prev = psi
            curr = self.matrix @ psi
            val = coef[0] * prev + coef[1] * curr
            for c in coef[2:]:
                prev, curr = curr, 2 * (self.matrix @ curr) - prev
                val += c * curr
            psi = val
            records.append(self.record(psi))
        return np.asarray(records)


def driven(times, phase, *, common=0.0, resonant=False, modulation_mhz=4.0):
    """Drive two detuned links and one static link in the site interaction picture."""

    def rhs(t, x):
        if resonant:
            a, b = np.exp(1j * np.asarray([common, common - phase]))
        else:
            a, b = (
                2
                * np.exp(1j * OMEGA * t)
                * np.cos(OMEGA * t - np.asarray([common, common - phase]))
            )
        x1, x2, x3 = x
        return (
            -1j
            * (J * modulation_mhz / 4)
            * np.array(
                [x2 + b.conjugate() * x3, x1 + a.conjugate() * x3, b * x1 + a * x2]
            )
        )

    sol = solve_ivp(
        rhs,
        (0.0, float(times[-1])),
        [1 + 0j, 0j, 0j],
        method="DOP853",
        t_eval=times,
        atol=5e-13,
        rtol=5e-12,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    return abs(sol.y.T) ** 2
