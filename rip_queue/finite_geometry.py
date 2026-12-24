"""From uniform radial flux to uniform incident intensity per surface area."""

import numpy as np
from fractions import Fraction
from . import two_joint as tj
from .two_geometry import opposite


def reweight(old, g, degree):
    """Retain the original quadrature weights before applying the radial measure."""
    x = g * np.array([(1 + v[-1]) ** degree for v in old])[:, None]
    return x / x.sum(axis=0)


def envelope(old):
    """Every pair may choose its own exponent in [0,2] and its own total mass."""
    cols = []
    for i, j in enumerate(opposite(old)):
        if i == j:
            v = np.zeros(len(old))
            v[i] = 1.0
            cols.append(v)
        elif old[i][-1] > 0:
            x = Fraction(old[i][-1])
            if not 0 < x < 1:
                raise ValueError("Invalid radial separation")
            upper = (1 + x) ** 2 / (2 * (1 + x * x))
            for p in (0.5, np.nextafter(float(upper), np.inf)):
                v = np.zeros(len(old))
                v[i], v[j] = p, 1 - p
                cols.append(v)
    return np.stack(cols, axis=1)
