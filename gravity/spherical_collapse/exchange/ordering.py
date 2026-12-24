"""Local parallel exclusion, its reversible record and a passive energy control."""

from math import comb

from .contacts import edge_histogram


def undo(state, moves):
    if len(state) != len(moves):
        raise ValueError("A move record must cover the whole ring.")
    return tuple(value ^ moves[i] ^ moves[i - 1] for i, value in enumerate(state))


def step(state):
    if not state or any(x not in (0, 1) for x in state):
        raise ValueError("Use a nonempty binary ring.")
    moves = tuple(x * (1 - state[(i + 1) % len(state)]) for i, x in enumerate(state))
    return undo(state, moves), moves


def prepare(state):
    if len(state) != 2 * sum(state) or not state:
        raise ValueError("The exact ordering result requires half filling.")
    history = []
    for _ in range(len(state) // 2 - 1):
        state, moves = step(state)
        history.append(moves)
    return state, tuple(history)


def history_bits(length):
    if length < 2 or length % 2:
        raise ValueError("Use an even ring with at least two sites.")
    return (comb(length, length // 2) // 2 - 1).bit_length()


def uniform_trial_energy(cycle, f):
    """Alternating-sign trial state on an even ring in units of hbar times flat hopping."""
    if len(cycle) % 2:
        raise ValueError("The alternating-sign trial state requires an even ring.")
    fixed, single, double = edge_histogram(cycle)
    return -2 * (fixed + single * f + double * f * f)


def layouts(length):
    """Count labelled, half-filled rings by the number of fixed–fixed bonds."""
    if length < 2 or length % 2:
        raise ValueError("Require positive even ring size")
    half = length // 2
    for runs in range(half, 0, -1):
        # Ordered positive lengths of both kinds of run, a marked first site,
        # and exactly 'runs' possible markings of each ring.
        count, remainder = divmod(length * comb(half-1, runs-1)**2, runs)
        assert not remainder
        yield half-runs, count
