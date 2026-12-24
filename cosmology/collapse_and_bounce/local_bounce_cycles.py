"""Finite rational enclosure of local clock cycles for the model's expanding leg."""
from fractions import Fraction
from math import isqrt


def half_cycle_bounds(min_radius, max_radius, light_per_cycle, tolerance):
    """Return (number of cells, lower cycles, upper cycles) for rational inputs."""
    values = (min_radius, max_radius, light_per_cycle, tolerance)
    if any(isinstance(value, float) for value in values):
        raise TypeError("Use integers, decimal strings, or fractions.")
    b, big_b, length, width = map(Fraction, values)
    if not (0 < b < big_b and length > 0 and width > 0):
        raise ValueError("Require 0 < min_radius < max_radius and positive scale and tolerance.")

    # s ranges from 0 to 1. This substitution cancels both turning-point
    # singularities. The increasing factor is a²/sqrt(a² + ab + b²).
    cells = 2
    while True:
        # Use one common rational grid for the integrand and both sums.
        # Rounding cell contributions individually as exact fractions with
        # unrelated denominators would cause unnecessary denominator growth.
        scale = cells**2
        lower_sum = upper_sum = 0
        previous = None
        for index in range(cells + 1):
            s = Fraction(index, cells)
            d = s**2 + (1-s)**2
            a = b + (big_b-b)*s**2/d
            squared = a**4 / (a**2 + a*b + b**2)
            scaled = squared * scale**2
            root_floor = isqrt(scaled.numerator // scaled.denominator)
            if previous is not None:
                last_d, last_floor = previous
                # cells is even, so d is monotone within each cell.
                lo = 2*last_floor / (length * max(d, last_d))
                hi = 2*(root_floor+1) / (length * min(d, last_d))
                lower_sum += lo.numerator // lo.denominator
                upper_sum += -(-hi.numerator // hi.denominator)
            previous = d, root_floor
        lower = Fraction(lower_sum, cells*scale)
        upper = Fraction(upper_sum, cells*scale)
        if upper-lower <= width:
            return cells, lower, upper
        cells *= 2


if __name__ == "__main__":
    cells, lower, upper = half_cycle_bounds(1, 4, 1, Fraction(1, 100))
    print(f"{cells} cells, {lower} <= reference cycles <= {upper}")
    print(f"Width {float(upper-lower):.6g} cycles")
