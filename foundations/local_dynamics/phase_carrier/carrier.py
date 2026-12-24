"""Single-excitation guide and finite reversible transport of an occupied site."""

from fractions import Fraction as Q

from quantum.electron_current.hajduch_electron_current import (
    add,
    conj,
    mul,
    norm,
    scale,
)
from simulator.local import ONE, ZERO, rotation

HALF_PHASE = (Q(1, 2), Q(1, 2))


def balanced(state, left, right, inverse=False):
    """Balanced sum and difference with a rational unitary matrix."""
    a, b = state[left], state[right]
    k = conj(HALF_PHASE) if inverse else HALF_PHASE
    state[left] = mul(k, add(a, b))
    state[right] = mul(k, add(a, scale(b, -1)))


def transfers(left, right, new_left, extra=Q(0)):
    """Joint masses crossing the link to the right and to the left."""
    if min(left, right, new_left, left + right - new_left, extra) < 0:
        raise ValueError("Negative occupation or counterflow")
    delta = left - new_left
    to_right = max(delta, 0) + extra
    to_left = max(-delta, 0) + extra
    if to_right > left or to_left > right:
        raise ValueError("Outgoing mass exceeds its site's occupation")
    return to_right, to_left


def move_rank(occupation, new_occupation, edge, site, rank):
    """Map a single integer microstate across a gate. Ranks are local to each site."""
    left, right = edge
    if not 0 <= rank < occupation[site]:
        raise ValueError("Rank outside occupied site's interval")
    delta = occupation[left] - new_occupation[left]
    if delta != new_occupation[right] - occupation[right]:
        raise ValueError("Link does not conserve the count")
    donor, receiver = (left, right) if delta >= 0 else (right, left)
    if site == donor and rank >= new_occupation[donor]:
        return receiver, occupation[receiver] + rank - new_occupation[donor]
    return site, rank


def path_protocol(turns):
    """Nearest-neighbor prepare, separate, change the outer phase and recombine."""
    state = [ZERO, ONE, ZERO]
    yield "localized", None, tuple(state)
    balanced(state, 0, 1)
    yield "split", (0, 1), tuple(state)
    state[1], state[2] = state[2], state[1]
    yield "separate", (1, 2), tuple(state)
    state[2] = mul(state[2], rotation(turns))
    yield "phase", None, tuple(state)
    state[1], state[2] = state[2], state[1]
    yield "return", (1, 2), tuple(state)
    balanced(state, 0, 1, inverse=True)
    yield "recombine", (0, 1), tuple(state)


def site_budgets(state):
    return tuple(norm(z) for z in state)


def global_sites(occupations):
    """Assign one fixed, uniformly drawn integer to an ordered configuration partition."""
    return [site for site, count in enumerate(occupations) for _ in range(count)]


def spectator():
    """Gate on A and C only. B has exactly one half of the norm before and after."""
    state = [(Q(1, 2), Q(0)), HALF_PHASE, (Q(1, 2), Q(0))]
    before = tuple(4 * q for q in site_budgets(state))
    balanced(state, 0, 2)
    after = tuple(4 * q for q in site_budgets(state))
    assert before == (1, 2, 1) and after == (2, 2, 0)
    before, after = tuple(map(int, before)), tuple(map(int, after))
    previous = global_sites(before)
    new_global = global_sites(after)
    rows = []
    for label, site in enumerate(previous):
        rank = label - sum(before[:site])
        new_local, _ = move_rank(before, after, (0, 2), site, rank)
        rows.append(
            dict(
                label=label,
                old=site,
                edge_update=new_local,
                whole_configuration_update=new_global[label],
            )
        )
    return rows
