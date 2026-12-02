"""Stationary spherical vacuum from a finite radial action; m = GM/c² is a length."""
from fractions import Fraction as F
from math import ceil
from typing import NamedTuple

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational


class Shell(NamedTuple):
    radius: F              # Circumference divided by 2 pi
    slope_squared: F       # Squared outward change in areal radius per proper length
    clock_squared: F       # Squared clock rate in the chosen common normalization

    @property
    def mass_length(self):
        return self.radius * (1 - self.slope_squared) / 2


def shell_action(masses, weights):
    """Radial action with the inner mass and outer weight fixed under variation."""
    masses, weights = tuple(map(rational, masses)), tuple(map(rational, weights))
    if len(masses) != len(weights) or len(masses) < 2:
        raise ValueError("Give one mass and weight at each of at least two shells.")
    bulk = sum(w * (right - left) for w, left, right in zip(weights, masses, masses[1:]))
    return bulk - weights[-1] * masses[-1]


def vacuum_shells(radii, mass_length, outer_weight=1):
    """Solve the stationary equations with inner mass and outer clock weight fixed."""
    radii = tuple(map(rational, radii))
    mass, weight = map(rational, (mass_length, outer_weight))
    if (len(radii) < 2 or mass < 0 or weight <= 0 or radii[0] <= 2 * mass
            or any(left >= right for left, right in zip(radii, radii[1:]))):
        raise ValueError("Use increasing exterior radii, nonnegative mass and positive weight.")
    # The adjoint balance makes the clock weight at each shell equal to the outer one.
    slope_squared = 1 - 2 * mass / radii[0]
    result = [Shell(radii[0], slope_squared, weight**2 * slope_squared)]
    for left, right in zip(radii, radii[1:]):
        slope_squared = 1 - (left / right) * (1 - slope_squared)
        result.append(Shell(right, slope_squared, weight**2 * slope_squared))
    return tuple(result)


def pulse_ratio(emitter, receiver, tolerance):
    """Enclose received/emitted frequency for identical stationary standards."""
    tol = rational(tolerance)
    if tol <= 0:
        raise ValueError("Give a positive absolute tolerance for the frequency ratio.")
    ratio_squared = emitter.clock_squared / receiver.clock_squared
    return root_bounds(ratio_squared, ceil(1 / tol))


if __name__ == "__main__":
    from gravity.field_equations.hajduch import static_gr_shell

    # Use the same physical spheres as the independent isotropic-coordinate reference.
    reference = [static_gr_shell(1, r) for r in (2, 4, 8)]
    radii = tuple(row[0] for row in reference)
    shells = vacuum_shells(radii, 1)
    assert all(shell.mass_length == 1 for shell in shells)
    # The independent variables M[1:] and w[:-1] have zero first variation.
    masses = [shell.mass_length for shell in shells]
    weights = [F(1)] * len(shells)
    action = shell_action(masses, weights)
    for index in range(1, len(shells)):
        trial = masses.copy()
        trial[index] += F(1, 17)
        assert shell_action(trial, weights) == action
        trial = weights.copy()
        trial[index - 1] -= F(1, 11)
        assert shell_action(masses, trial) == action
    assert [shell.clock_squared for shell in shells] == [f**2 for _, _, f in reference]
    first, middle, last = shells
    expected = F(27, 35)
    assert first.clock_squared / middle.clock_squared == expected**2
    # A grid containing the exact rational root returns a point enclosure.
    assert pulse_ratio(first, middle, F(1, 3500)) == (expected, expected)
    extra = (radii[0] + radii[1]) / 2
    refined = vacuum_shells((radii[0], extra, radii[1], radii[2]), 1)
    assert (refined[0], *refined[2:]) == shells
    renormalized = vacuum_shells(radii, 1, "2.5")
    assert pulse_ratio(renormalized[0], renormalized[2], "1e-9") == pulse_ratio(first, last, "1e-9")
    assert ((middle.clock_squared - first.clock_squared) * (1 / first.radius - 1 / last.radius)
            == (last.clock_squared - first.clock_squared) * (1 / first.radius - 1 / middle.radius))
    flat = vacuum_shells((1, 2, 7), 0)
    assert pulse_ratio(flat[0], flat[-1], 1) == (1, 1)
    # Irrational clock ratio on rational input, close to the static horizon.
    a, b = vacuum_shells(("2.001", 5), 1)
    lo, hi = pulse_ratio(a, b, "1e-12")
    assert lo**2 <= a.clock_squared / b.clock_squared <= hi**2 and hi - lo <= F("1e-12")
    print("Enclosed mass lengths:", *(s.mass_length for s in shells))
    print("Inner to middle received/emitted frequency ratio:", expected)
