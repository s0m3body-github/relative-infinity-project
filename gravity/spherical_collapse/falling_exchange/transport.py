"""Finite shell-load deposits and a two-channel exchange with a common inward current."""

from dataclasses import dataclass
from fractions import Fraction as F

from gravity.spherical_collapse.collapse import RELEASE
from gravity.spherical_collapse.exchange import contacts
from gravity.spherical_collapse.exterior.interval import I
from gravity.static_fields.finite_gravity import rational

X0 = F(1, RELEASE)
ENERGY = I(1 - X0).sqrt()


@dataclass(frozen=True)
class Exposure:
    load: list
    deposit: int


def expose(shell, exterior, flux, slots, banks):
    """Populate only the newly exposed shell from its adjacent exterior and carried flux."""
    if shell < 1 or not exterior or slots < 1 or banks < 1:
        raise ValueError("Supply the next outer shell and a finite positive register.")
    flux = rational(flux)
    profile = [rational(p) for p in exterior]
    new = profile[0] + flux / (shell * (shell + 1))
    occupied = slots * new
    if occupied.denominator != 1 or not 0 <= occupied <= slots * banks:
        raise ValueError("The chosen port registers cannot represent the deposit.")
    return Exposure([new, *profile], 2 * shell**2 * int(occupied))


def sweep(first, loads, flux):
    """Reciprocal bit-exchange mean update including overflow banks."""
    loads = [rational(p) for p in loads]
    flux = rational(flux)
    if first < 1 or not loads or min(loads) < 0 or flux < 0:
        raise ValueError("Use nonnegative load and a positive inner shell label.")
    banks = max(1, 1 + flux // first, -(-max(loads) // 1))
    return [
        p * banks
        for p in contacts.load_step(first, [p / banks for p in loads], flux / banks)
    ]


def busy_gain2(banks):
    """Square of the single bright current from a fixed endpoint to all occupied modes."""
    if not banks or not banks[0] or any(len(row) != len(banks[0]) for row in banks):
        raise ValueError("Use nonempty equally sized port banks.")
    return sum(contacts.squared_collective_rate([1], row) for row in banks)


def rail_speed(drift, rail, staggered):
    if rail not in (-1, 1):
        raise ValueError("Use one of the two propagation rails.")
    return (rail - drift) * (-1 if staggered else 1)


@dataclass(frozen=True)
class SurfaceState:
    radius: I
    drift: I
    momentum: I
    clock_rate: I
    radial_speed: I


def surface_state(infall):
    """Positive rest-energy branch of the exchange symbol at given inward proper speed."""
    s = infall if isinstance(infall, I) else I(infall)
    x = X0 + s * s
    u = x.sqrt()
    p = X0 / (u * ENERGY + s)
    lorentz = ENERGY + u * p
    return SurfaceState(1 / x, u, p, 1 / lorentz, p / lorentz - u)


def swap_memory(initial, stream):
    """Send each incoming bit into the next memory cell and return its former contents."""
    if not initial:
        raise ValueError("At least one memory cell is needed.")
    memory = list(initial)
    output = []
    for i, bit in enumerate(stream):
        j = i % len(memory)
        output.append(memory[j])
        memory[j] = bit
    return tuple(memory), tuple(output)
