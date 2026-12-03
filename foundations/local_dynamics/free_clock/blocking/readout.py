"""Finite two-term clock readout on the calibrated regular four-sector boundary."""

import argparse
from fractions import Fraction as Q


EMPTY = (Q("2.8722813232"), Q("2.8722813233"))
ERROR = Q("0.000174")
EDGE_FACTOR = 1021


def clock_shift(mass):
    t = 25 * mass
    return t * (4 - 5 * t) / 400


def predict(mass_length, max_edge=None):
    """Enclose the refined count, or a stationary finite count on the proved charts."""
    if isinstance(mass_length, float) or isinstance(max_edge, float):
        raise TypeError("Pass rational mass and edge data, for example '0.02'")
    mass = Q(mass_length)
    if not 0 <= mass <= Q(1, 25):
        raise ValueError("Mass length must be between zero and 1/25")
    shift = clock_shift(mass)
    error = ERROR
    if max_edge is not None:
        edge = Q(max_edge)
        if not 0 < edge <= Q("0.001"):
            raise ValueError("The proved finite mesh bound needs 0 < max edge <= 0.001")
        error += EDGE_FACTOR * edge
    return EMPTY[0] + shift - error, EMPTY[1] + shift + error


def display(value, up):
    scale = 10**10
    q = scale * value
    n = -((-q.numerator) // q.denominator) if up else q.numerator // q.denominator
    return f"{n//scale}.{n%scale:010d}"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "mass", help="Mass length in boundary units, between 0 and 1/25"
    )
    parser.add_argument(
        "--max-edge", help="Largest proper segment in either prepared regular mesh"
    )
    args = parser.parse_args()
    low, high = predict(args.mass, args.max_edge)
    print(f"Clock count in [{display(low,False)}, {display(high,True)}]")
