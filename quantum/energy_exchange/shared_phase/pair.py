"""Energy, current and population coordinates for one normalized resonant doublet."""

from fractions import Fraction as Q
from typing import NamedTuple

from simulator.local import rotation


class Pair(NamedTuple):
    # z = p_A - p_B, x+iy = 2 (H_BA/|H_BA|) rho_AB
    z: Q
    x: Q
    y: Q

    def exchange(self, cycles, bits=32):
        c, s = rotation(cycles, bits)
        return Pair(c * self.z - s * self.y, self.x, s * self.z + c * self.y)

    def phase_at_b(self, turns, bits=32):
        c, s = rotation(turns, bits)
        return Pair(self.z, c * self.x + s * self.y, c * self.y - s * self.x)

    def population_b(self):
        return (1 - self.z) / 2


LOCALIZED = Pair(Q(1), Q(0), Q(0))


def swap(cycles):
    return 1 - LOCALIZED.exchange(cycles).population_b()


def receiver(turns, analyser=Q(0), erase=False):
    state = LOCALIZED.exchange(Q(1, 4))
    # Each ideal full transfer moves the occupied branch with amplitude i.
    # The reference vacuum stays in place. The net phase of two transfers is pi.
    state = state.phase_at_b(Q(1, 2))
    if erase:
        state = Pair(state.z, Q(0), Q(0))
    return state.phase_at_b(turns + analyser).exchange(Q(1, 4)).population_b()
