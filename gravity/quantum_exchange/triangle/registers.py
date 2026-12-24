"""One real hopping rule on a three-site ring with two finite energy registers."""

from fractions import Fraction as Q
from typing import NamedTuple

from simulator import energy_path
from simulator.energy_path import adjacent as adjacent


class Record(NamedTuple):
    occupations: tuple
    register_quanta: Q
    contrast_error: Q


def packet(n, phase):
    """Integer quadratures; phase counts quarter turns and pump A has m quanta."""
    if type(n) is not int or n < 1 or phase not in (-1, 0, 1):
        raise ValueError("Use positive integer width and a supported phase sign")
    re = [0] * (6 * n + 2)
    im = re.copy()
    for m in range(1, 2 * n):
        w = min(m, 2 * n - m)
        a, b = ((1, 0), (0, 1), (-1, 0), (0, -1))[(m * phase) % 4]
        re[3 * m + 1], im[3 * m + 1] = w * a, w * b
    return re, im


def _record(state, n):
    weights = state.weights()
    # Vertex order in each cell is Q2, Q1, Q3; the final cell lacks Q3.
    occupations = tuple(Q(sum(weights[j::3]), state.weight_divisor) for j in (1, 0, 2))
    register_quanta = Q(
        sum(w * (2 * n - int(j % 3 == 2)) for j, w in enumerate(weights)),
        state.weight_divisor,
    )
    return Record(occupations, register_quanta, state.observable_error)


def evolve(n, phase, x, degree):
    """Register occupations at a specified rational hopping angle."""
    return _record(energy_path.at_angle(packet(n, phase), x, degree), n)


def readout(time_ns, phase, n=128):
    """Use both finite supplies and the nominal 2 MHz hopping per link."""
    state = energy_path.propagate(packet(n, phase), Q(2, 1000), time_ns, degree=36)
    _, p2, p3 = _record(state, n).occupations
    return p3 - p2, state.observable_error


def loop_overlap(n):
    """Magnitude of the expectation of transferring a quantum from A to B."""
    if type(n) is not int or n < 1:
        raise ValueError("Use positive integer width")
    return 1 - Q(3, 2 * n * n + 1)


def transitions(state, cap, *, counter=False):
    """Physical terminal moves of unit strength before fixing total energy."""
    site, a, b = state
    sign = 1 if counter else -1  # pump change when raising the qubit site to Q3
    moves = []
    if not counter and site in (1, 2):
        moves.append((3 - site, a, b))
    if site == 1:
        moves.append((3, a, b + sign))
    elif site == 2:
        moves.append((3, a + sign, b))
    elif site == 3:
        moves.extend([(1, a, b - sign), (2, a - sign, b)])
    else:
        raise ValueError("Unknown site")
    return [v for v in moves if 0 <= v[1] <= cap and 0 <= v[2] <= cap]


def source_witnesses(cap=4):
    """Entries of [H0,Vcounter] and [Vres,Vcounter] in units hf_d J and J²."""
    if cap < 2:
        raise ValueError("Require an interior upward register step")

    def bare(v):
        return v[1] + v[2] + int(v[0] == 3)

    def paths(initial, final, first_counter):
        return sum(
            final in transitions(mid, cap, counter=not first_counter)
            for mid in transitions(initial, cap, counter=first_counter)
        )

    out = []
    for initial, final in [((2, 1, 1), (3, 2, 1)), ((1, 1, 1), (3, 2, 1))]:
        direct = (bare(final) - bare(initial)) * (
            final in transitions(initial, cap, counter=True)
        )
        out.append((direct, paths(initial, final, True) - paths(initial, final, False)))
    return out
