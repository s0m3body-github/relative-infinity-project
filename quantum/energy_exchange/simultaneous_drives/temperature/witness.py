"""Balanced physical spin preparations under the same resonant X pulse."""

from fractions import Fraction


def balanced_density(states):
    """The Bloch vector of the equally weighted density operator."""
    return tuple(
        Fraction(sum(column), len(states)) for column in zip(*states, strict=True)
    )


def path_turns_squared(bloch):
    """Squared path length in Bloch-sphere turns under one full resonant rotation around x."""
    x, y, z = map(Fraction, bloch)
    if x * x + y * y + z * z != 1:
        raise ValueError("This path test uses a pure initial spin state")
    return 1 - x * x
