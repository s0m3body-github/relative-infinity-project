"""A four-byte record of a normalized weak source for bounded velocity queries."""

from fractions import Fraction as Q

from gravity.static_fields.finite_gravity import rational
from .pair import dot, velocity, weight

SOURCE_SPEED = Q(1, 10)
PROBE_SPEED = Q(1, 5)
ENERGY_MAX = Q(1, 99)
CURRENT_MAX = Q(10, 99)
BITS = (7, 8, 8, 9)
LIMITS = ((Q(0), ENERGY_MAX),) + ((-CURRENT_MAX, CURRENT_MAX),) * 3


def encode(streams):
    """Return four bytes and the separately needed, unquantized source strength."""
    total, kinetic = Q(0), Q(0)
    current = [Q(0)] * 3
    for scale, v in streams:
        scale = rational(scale)
        v = velocity(v, SOURCE_SPEED)
        if scale < 0:
            raise ValueError("The certificate assumes nonnegative source weights")
        total += scale
        square = dot(v, v)
        w = scale / (1 - square)
        kinetic += w * square
        for i in range(3):
            current[i] += w * v[i]
    if total <= 0:
        raise ValueError("A normalized source needs a positive total")
    result = 0
    for value, (low, high), bits in zip((kinetic, *current), LIMITS, BITS, strict=True):
        bins = 1 << bits
        index = min(bins - 1, (value / total - low) * bins // (high - low))
        result = (result << bits) | index
    return result.to_bytes(4, "big"), total


def read(packet, probe):
    if not isinstance(packet, bytes) or len(packet) != 4:
        raise ValueError("A source packet is exactly four bytes")
    v = velocity(probe, PROBE_SPEED)
    data = int.from_bytes(packet, "big")
    unpacked = []
    for (low, high), bits in reversed(tuple(zip(LIMITS, BITS, strict=True))):
        bins = 1 << bits
        index = data & (bins - 1)
        data >>= bits
        unpacked.append(low + (high - low) * Q(2 * index + 1, 2 * bins))
    kinetic, *current = reversed(unpacked)
    speed2 = dot(v, v)
    return 2 * (1 + kinetic * (1 + speed2 / 2) - 2 * dot(v, current)) / (1 - speed2) - 1


def bound():
    """Uniform absolute error in work response per unit of total source strength."""
    p = PROBE_SPEED
    angular = ENERGY_MAX * p * p / (1 - p * p)
    kinetic = 2 * (1 + p * p / 2) / (1 - p * p) * ENERGY_MAX / (2 * (1 << BITS[0]))
    # Half-bin errors for x,y,z have length proportional to sqrt(1+1+1/4).
    current = 4 * p / (1 - p * p) * Q(3, 2) * CURRENT_MAX / (1 << 8)
    return angular + kinetic + current


def rank_witness():
    """Rank over Q of a matrix of ten allowed source/probe velocity responses."""
    h = Q(1, 20)
    axes = [tuple(h * int(i == j) for i in range(3)) for j in range(3)]
    velocities = [(0, 0, 0), *axes, *[tuple(-x for x in a) for a in axes]]
    velocities += [
        tuple(a + b for a, b in zip(axes[i], axes[j]))
        for i, j in [(0, 1), (0, 2), (1, 2)]
    ]
    matrix = [[weight(a, b) for b in velocities] for a in velocities]
    rank = 0
    for j in range(len(velocities)):
        pivot = next((i for i in range(rank, len(matrix)) if matrix[i][j]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        for i in range(rank + 1, len(matrix)):
            factor = matrix[i][j] / matrix[rank][j]
            matrix[i] = [
                x - factor * y for x, y in zip(matrix[i], matrix[rank], strict=True)
            ]
        rank += 1
    return rank
