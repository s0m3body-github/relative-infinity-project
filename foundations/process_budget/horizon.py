"""One-bit radial relays with identical weak-field loads and different escape records."""

from fractions import Fraction


def load_fraction(x, saturated=False):
    """Dimensionless inward speed squared, at compactness x = 2GM/(r c²)."""
    if x < 0:
        raise ValueError("Compactness must be nonnegative.")
    if saturated and x > Fraction(1, 2):
        return 1 - 1/(4*x)
    return x


def reachable(start, boundary, steps, reopen=None, saturated=False):
    if min(start, boundary, steps) < 0 or (reopen is not None and reopen < 0):
        raise ValueError("Shell numbers and event depths must be nonnegative.")
    shells = {start}
    for tick in range(steps):
        dest = set()
        for shell in shells:
            dest.add(max(0, shell-1))
            compactness = Fraction(boundary+1, shell+1)
            outward = load_fraction(compactness, saturated) < 1 or (reopen is not None and tick >= reopen)
            dest.add(shell + int(outward))
        shells = dest
    return shells
