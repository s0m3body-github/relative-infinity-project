"""Finite-time comparisons of square-root and flat controller ladders."""

from fractions import Fraction as Q

from gravity.static_fields.compare_static_gravity import root_bounds

PI_UPPER = Q(22, 7)
TIME_UNIT = 2 * PI_UPPER * Q(2, 1000)  # upper bound on j in radians/ns


def variance(width):
    if type(width) is not int or width < 1:
        raise ValueError("Positive integer packet half-width required")
    return Q(width**4 - 1, 5 * (2 * width**2 + 1))


def contrast_error(mean, width, ns):
    """Uniform difference of norm-one site readouts on the same ladder."""
    if mean < width or ns < 0:
        raise ValueError("Packet must fit above the vacuum at nonnegative time")
    x = TIME_UNIT * ns
    _, sigma = root_bounds(variance(width), 10**10)
    return min(Q(2), 2 * (x * (4 * sigma + 2) + 4 * x * x) / mean)


def coherent_error(mean, ns):
    """Vacuum-block bound for the oscillator vs the prescribed cosine drive."""
    if mean < 1 or ns < 0:
        raise ValueError("Positive occupation and nonnegative time required")
    return min(Q(2), 4 * (TIME_UNIT * ns) ** 2 / mean)


def padding(mean, width, ns, tolerance=Q(1, 10**8), *, harmonic=True):
    """Distance to first omitted level, and outward state-norm cutoff bound."""
    if not (1 <= width <= mean and ns >= 0 and 0 < tolerance < 1):
        raise ValueError("Invalid level window, observation time or tolerance")
    x = TIME_UNIT * ns
    square = Q(16)  # four boundary faces
    distance = 0
    while square > tolerance * tolerance:
        distance += 1
        square *= (x / distance) ** 2
        if harmonic:
            square *= Q(mean + width - 1 + distance, mean)
    upper = root_bounds(square, 10**16)[1]
    return distance, upper


def coherent_cutoff(mean, ns, tolerance=Q(1, 10**8)):
    """First omitted *total displaced* photon sector, and norm leakage bound."""
    if not (mean > 0 and ns >= 0 and 0 < tolerance < 1):
        raise ValueError("Invalid coherent cutoff request")
    x = TIME_UNIT * ns
    square = Q(1)
    distance = 0
    while square > tolerance * tolerance:
        distance += 1
        # Norm of summed creation into the next sector <= sqrt(2*distance).
        square *= 2 * x * x / (mean * distance)
    return distance, root_bounds(square, 10**16)[1]


def circulation_overlap(mean, width):
    """Interval for the resonant fixed-total phase-odd coefficient divided by 2."""
    if not 1 <= width <= mean:
        raise ValueError("Invalid packet")
    norm = width * (2 * width * width + 1) // 3
    low = high = Q(0)
    for k in range(1 - width, width):
        w = (width - abs(k)) * (width - abs(k - 1))
        a, b = root_bounds(Q((mean + k) * (mean - k + 1), mean**2), 10**14)
        low += w * a
        high += w * b
    return low / norm, high / norm


if __name__ == "__main__":
    for t in (200, 1400):
        for n, w in ((24, 24), (576, 24), (524288, 24)):
            print(
                "N, w, ns",
                n,
                w,
                t,
                "contrast upper",
                float(contrast_error(n, w, t)),
                "padding",
                padding(n, w, t)[0],
                "coherent vs classical upper",
                float(coherent_error(n, t)),
            )
    for n in (24, 128):
        print("broad overlap", n, *(float(v) for v in circulation_overlap(n, n)))
