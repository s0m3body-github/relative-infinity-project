"""Reciprocal load exchanges and coherent contacts on an ordered shell graph."""

from fractions import Fraction as F
from itertools import chain, pairwise

from gravity.spherical_collapse.exterior.interval import I
from gravity.static_fields.finite_gravity import rational

ALTERNATING = (0, 1)
GROUPED = (0, 0, 1, 1, 0, 1, 0, 1)
DOUBLE = (1, 1)
FIXED = (0, 0)


def port_counts(last):
    """Outgoing ports given the two-sided area count and the regular origin."""
    incoming = 0
    for j in range(1, last + 1):
        outgoing = 2 * j * j - incoming
        yield outgoing
        incoming = outgoing


def vacuum_loads(first, last, flux):
    """Eliminate the empty outer tail, then solve the adjacent current balances."""
    flux = rational(flux)
    if not 0 <= flux < first <= last or first < 1:
        raise ValueError("Use unsaturated exterior shells and nonnegative source flux.")
    ports = list(port_counts(last))
    result = [flux / last]
    for j in range(last - 1, first - 1, -1):
        result.append(result[-1] + flux / ports[j - 1])
    return result[::-1]


def swap_cycle(j, slots, flux):
    """Execute individual bit exchanges and a local permutation in an empty shell."""
    counts = [p * slots for p in vacuum_loads(j - 1, j + 1, flux)]
    if any(n.denominator != 1 for n in counts):
        raise ValueError("This exact layout needs integral busy counts.")
    left, here, right = (
        bytearray([1] * int(n) + [0] * (slots - int(n))) for n in counts
    )
    inward, outward = j * (j - 1), j * (j + 1)
    before = here * (inward + outward)
    # Each port exchanges its bit with the corresponding bit at the neighbour.
    after = left * inward + right * outward
    lost = [i for i, (a, b) in enumerate(zip(before, after, strict=True)) if a > b]
    gained = [i for i, (a, b) in enumerate(zip(before, after, strict=True)) if b > a]
    for i, k in zip(lost, gained, strict=True):
        after[i], after[k] = after[k], after[i]
    assert before == after
    return inward * (sum(left) - sum(here)), outward * (sum(here) - sum(right))


def load_step(first, occupancy, flux):
    """One synchronous reciprocal exchange at each face plus the boundary currents."""
    incoming = rational(flux)
    occupancy = [rational(p) for p in occupancy]
    if first < 1 or not occupancy or not 0 <= incoming < first:
        raise ValueError("Require exterior shells with unsaturated source flux.")
    updated = []
    for i, here in enumerate(occupancy):
        j = first + i
        outgoing = (
            j * (j + 1) * (here - occupancy[i + 1])
            if i + 1 < len(occupancy)
            else j * here
        )
        updated.append(here + (incoming - outgoing) / (2 * j * j))
        incoming = outgoing
    return updated


def squared_collective_rate(left, right):
    """Squared bright-state singular value in units of the fully open contact."""
    if not left or not right or any(x not in (0, 1) for x in chain(left, right)):
        raise ValueError("A face consists of nonempty binary availability data.")
    # A projected constant matrix has rank at most one. Its sole squared
    # singular value equals its Frobenius norm squared.
    return F(sum(a * b for a in left for b in right), len(left) * len(right))


def edge_histogram(cycle):
    if not cycle or any(x not in (0, 1) for x in cycle):
        raise ValueError("Use a nonempty ring of fixed (0) or gated (1) sites.")
    edges = [a + b for a, b in pairwise((*cycle, cycle[0]))]
    return tuple(F(edges.count(k), len(edges)) for k in (0, 1, 2))


def ppn(cycle):
    """Under the common quadratic metric extension, after Newtonian normalization."""
    _, single, double = edge_histogram(cycle)
    return 2 - single - 2 * double, F(1)


def area_radius(label, clock_rate, weights):
    """Circumference measured with the local oscillator, in flat radial units."""
    fixed, single, double = weights
    if single == 1:
        return I(label) if not isinstance(label, I) else label
    return label * (fixed * clock_rate + single + double / clock_rate)


def geometric_mass(label, cycle):
    """Twice the spherical geometric mass from angular circumference and radial radar."""
    label = rational(label)
    if label <= 1:
        raise ValueError("Require the unsaturated exterior in unit source radii.")
    p = 1 / label
    f = I(1 - p).sqrt()
    fixed, single, double = weights = edge_histogram(cycle)
    derivative = (
        fixed * (1 - p / 2) / f + single + double * (1 - 3 * p / 2) / (f * f * f)
    )
    return area_radius(label, f, weights) * (1 - (1 - p) * derivative * derivative)
