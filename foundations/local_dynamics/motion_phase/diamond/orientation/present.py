"""Exact spin-1 moment coordinates in the Cartesian spin basis (hbar = 1)."""

from fractions import Fraction as F
from quantum.electron_current.hajduch_electron_current import conj, mul

CYCLIC = ((0, 1, 2), (1, 2, 0), (2, 0, 1))


def moments(rho):
    """Return the orientation and the symmetric traceless alignment."""
    s = tuple(-2*rho[j][k][1] for i, j, k in CYCLIC)
    q = tuple(tuple(F(i == j, 3) - rho[i][j][0] for j in range(3)) for i in range(3))
    return s, q


def density(s, q):
    imag = [[F(0)]*3 for _ in range(3)]
    for i, j, k in CYCLIC:
        imag[j][k] = -F(s[i], 2)
        imag[k][j] = F(s[i], 2)
    return [[(F(i == j, 3)-q[i][j], imag[i][j]) for j in range(3)] for i in range(3)]


def quarter_cycle(orientation, wait_sign):
    """Return initial and final bright probabilities for |±x> and a balanced tip."""
    if orientation not in (-1, 1) or wait_sign not in (-1, 1):
        raise ValueError("Both signs must be ±1")
    diagonal_q = (F(1, 3), -F(1, 6), -F(1, 6))
    q = [[diagonal_q[i] if i == j else 0 for j in range(3)] for i in range(3)]
    rho = density((orientation, 0, 0), q)
    phases = [(0, -wait_sign), (0, -wait_sign), (1, 0)]
    evolved = [[mul(mul(phases[i], rho[i][j]), conj(phases[j]))
                for j in range(3)] for i in range(3)]
    # An x rotation by pi/4 followed by detection of z projects on (y+z)/sqrt(2).
    final = sum(evolved[i][j][0] for i in (1, 2) for j in (1, 2))/2
    return rho[2][2][0], final


def future_difference_bound_squared(diagonal, real, imaginary):
    """Bound a common future outcome given simultaneous absolute mismatch bounds.

    The first triple bounds population differences of two normalized spin-1
    states. The other triples bound their real and imaginary coherences in the
    three distinct coordinate pairs, before an identical physical channel.
    """
    if any(len(part) != 3 for part in (diagonal, real, imaginary)):
        raise ValueError("Supply the three bounds in each group")
    entries = [F(x) for part in (diagonal, real, imaginary) for x in part]
    if min(entries) < 0:
        raise ValueError("Absolute mismatch bounds must be nonnegative")
    frobenius_squared = sum(x*x for x in entries[:3]) + 2*sum(x*x for x in entries[3:])
    return min(F(1), F(2, 3)*frobenius_squared)
