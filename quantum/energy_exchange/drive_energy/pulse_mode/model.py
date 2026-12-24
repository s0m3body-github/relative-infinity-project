"""Input-shaped oscillator and a mode-resolved moment calculation for the line.

Time is in microseconds. Matrices are real in the parent study's phase convention.
"""

from dataclasses import dataclass
from math import erf, factorial, log, pi, sqrt
from fractions import Fraction as Q

import numpy as np
from scipy.integrate import solve_ivp

from gravity.static_fields.compare_static_gravity import root_bounds
from ..apparatus import CAL
from ..analyse import acceptance_sensitivity


@dataclass(frozen=True)
class Pulse:
    angle_pi: float
    apparatus: object = CAL

    @property
    def squared_norm(self):
        """Integral of the square of omega(t,1 rad), in inverse microseconds."""
        a = self.apparatus
        w = a.edge_us
        if not w:
            return 1 / a.pulse_us
        sigma = w / sqrt(8 * log(2))
        sq_area = a.pulse_us - 4 * w + sqrt(pi) * sigma * erf(2 * w / sigma)
        return a.omega(a.pulse_us / 2, 1.0) ** 2 * sq_area

    @property
    def beta(self):
        return (
            self.angle_pi
            * pi
            * sqrt(self.squared_norm / (4 * self.apparatus.line_rate))
        )

    def mode(self, t):
        return self.apparatus.omega(t, 1.0) / sqrt(self.squared_norm)


def effects():
    rules = {}
    for rule, a in (("nominal", CAL), ("acceptance", acceptance_sensitivity())):
        rules[rule] = np.array(
            (
                (1.0, 1.0),
                (a.ground_fidelity, 1 - a.ground_fidelity),
                (1 - a.excited_fidelity, a.excited_fidelity),
            )
        )
    return rules


def displaced_tail(cutoff):
    """Uniform squared upper bound for reaching the first omitted fluctuation level.

    Integral of the coupling <= sqrt(Gamma*T) < sqrt(51/1000).
    """
    return Q(51, 1000) ** cutoff / factorial(cutoff)


def conditional_cutoff_error(cutoff):
    """Outward bound in photons for the two measured readout rules and beta <= 45."""

    def upper_root(x):
        return root_bounds(x, 10**24)[1]

    tail = displaced_tail(cutoff)
    tail_moment = cutoff * tail + displaced_tail(cutoff + 1) / (
        1 - Q(51, 1000 * (cutoff + 2))
    )
    norm = cutoff - 1 + 90 * upper_root(Q(cutoff))
    # The two calibrated terminal effects have minimum weight above 1/4000.
    return 4000 * (
        4 * upper_root(tail) * norm + tail_moment + 90 * upper_root(tail_moment)
    )


def advance_segmented(rhs, initial, a, tolerance):
    # The shape changes analytic form at either end of the plateau.
    out = initial.reshape(-1)
    edges = sorted(set([0.0, 2 * a.edge_us, a.pulse_us - 2 * a.edge_us, a.pulse_us]))
    for start, stop in zip(edges, edges[1:]):
        sol = solve_ivp(
            rhs,
            (start, stop),
            out,
            method="DOP853",
            atol=tolerance * 1e-3,
            rtol=tolerance,
        )
        if not sol.success:
            raise RuntimeError(sol.message)
        out = sol.y[:, -1]
    return out.reshape(initial.shape)


def literal(pulse, cutoff=10, tolerance=2e-9):
    """One global oscillator; discard orthogonal line modes before evolution."""
    a = pulse.apparatus
    beta = pulse.beta
    shape_norm = sqrt(pulse.squared_norm)
    fluct = np.diag(np.sqrt(np.arange(1, cutoff)), 1)
    ladder = fluct + beta * np.eye(cutoff)
    generator = np.block(
        [[np.zeros_like(ladder), -ladder.T], [ladder, np.zeros_like(ladder)]]
    )
    up = a.bath_excited * a.relaxation_rate
    down = (1 - a.bath_excited) * a.relaxation_rate - a.line_rate
    if min(up, down) < 0:
        raise ValueError("Invalid residual bath rates")
    coherence = (up + down) / 2 + a.dephasing_rate

    def rhs(t, vec):
        rho = vec.reshape((2 * cutoff, 2 * cutoff))
        g = sqrt(a.line_rate) * a.omega(t, 1.0) / shape_norm
        change = g * (generator @ rho - rho @ generator)
        bath = up * rho[:cutoff, :cutoff] - down * rho[cutoff:, cutoff:]
        change[:cutoff, :cutoff] -= bath
        change[cutoff:, cutoff:] += bath
        change[:cutoff, cutoff:] -= coherence * rho[:cutoff, cutoff:]
        change[cutoff:, :cutoff] -= coherence * rho[cutoff:, :cutoff]
        return change.ravel()

    initial = np.zeros_like(generator)
    initial[0, 0] = 1 - a.initial_excited
    initial[cutoff, cutoff] = a.initial_excited
    total = advance_segmented(rhs, initial, a, tolerance)
    if abs(np.trace(total) - 1) > 2e-10 or np.linalg.eigvalsh(total).min() < -2e-8:
        raise ArithmeticError("Mode state lost normalization or positivity")
    blocks = np.stack((total[:cutoff, :cutoff], total[cutoff:, cutoff:]))
    counts = beta * (fluct + fluct.T) + fluct.T @ fluct
    p = blocks.trace(axis1=1, axis2=2)
    energy = np.einsum("ab,qba->q", counts, blocks)
    return {rule: (e @ energy) / (e @ p) for rule, e in effects().items()}


def line_modes(pulse, tolerance=2e-9):
    """Traveling line. Accumulate displaced amplitude, mode number and total number."""
    a = pulse.apparatus
    beta = pulse.beta
    norm = sqrt(pulse.squared_norm)
    jump = np.array([[0.0, -sqrt(a.line_rate)], [0.0, 0.0]])
    up = a.bath_excited * a.relaxation_rate
    down = a.relaxation_rate - up
    transverse = a.relaxation_rate / 2 + a.dephasing_rate

    def rhs(t, vec):
        matrices = vec.reshape(4, 2, 2)
        rho, amp, mode, total = matrices
        omega = a.omega(t, pulse.angle_pi * pi)
        u = a.omega(t, 1.0) / norm
        gg, ge, eg, ee = (
            matrices[:, 0, 0],
            matrices[:, 0, 1],
            matrices[:, 1, 0],
            matrices[:, 1, 1],
        )
        rate = (omega / 2) * (ge + eg) + up * gg - down * ee
        slope = (omega / 2) * (gg - ee)
        d = np.empty_like(matrices)
        d[:, 0, 0], d[:, 1, 1] = -rate, rate
        d[:, 0, 1], d[:, 1, 0] = slope - transverse * ge, slope - transverse * eg
        d[1] += u * (jump @ rho)
        cross = amp @ jump.T
        d[2] += u * (cross + cross.T)
        d[3] += jump @ rho @ jump.T
        return d.ravel()

    initial = np.zeros((4, 2, 2))
    initial[0] = np.diag([1 - a.initial_excited, a.initial_excited])
    rho, amp, mode, total = advance_segmented(rhs, initial, a, tolerance)
    if (
        min(np.linalg.eigvalsh(mode).min(), np.linalg.eigvalsh(total - mode).min())
        < -2e-8
    ):
        raise ArithmeticError("Negative output mode occupation")
    result = {}
    for rule, e in effects().items():
        p = e @ rho.diagonal()
        cross = 2 * beta * (e @ amp.diagonal()) / p
        occupied = (e @ mode.diagonal()) / p
        scattered = (e @ total.diagonal()) / p
        result[rule] = dict(
            probability=p,
            mode_excess=cross + occupied,
            orthogonal=scattered - occupied,
            total_excess=cross + scattered,
            interference=cross,
            mode_fluctuations=occupied,
            all_fluctuations=scattered,
        )
    return result
