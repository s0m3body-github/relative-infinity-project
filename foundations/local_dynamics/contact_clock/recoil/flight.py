"""Finite recording of work sampled along a prescribed straight flight in a weak field."""

from fractions import Fraction as Q
from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational
from . import packet
from .pair import dot, triple, velocity, weight

DISTANCE_SCALE = 2**20
REST = (0, 0, 0)
MAX_WORK = weight((packet.SOURCE_SPEED, 0, 0), (-packet.PROBE_SPEED, 0, 0))


def _window(duration, clearance, samples):
    t, d = map(rational, (duration, clearance))
    if min(t, d) <= 0 or type(samples) is not int or samples < 1:
        raise ValueError("Use positive duration, minimum distance and integer count")
    return t, d


def _samples(sources, start, probe, duration, clearance, samples):
    """Midpoint weights in units of total rest mass / clearance, with c=1."""
    t, d = _window(duration, clearance, samples)
    x, p = triple(start), velocity(probe, packet.PROBE_SPEED)
    streams = []
    for mass, position, speed in sources:
        m = rational(mass)
        b = velocity(speed, packet.SOURCE_SPEED)
        separation = tuple(xi - zi for xi, zi in zip(x, triple(position)))
        drift = tuple(pi - bi for pi, bi in zip(p, b))
        drift2 = dot(drift, drift)
        nearest = min(t, max(0, -dot(separation, drift) / drift2)) if drift2 else 0
        closest = tuple(ri + nearest * vi for ri, vi in zip(separation, drift))
        if m <= 0 or dot(closest, closest) < d * d:
            raise ValueError(
                "The flight needs positive masses and the stated clearance throughout"
            )
        streams.append((m, b, 1 - dot(b, b), separation, drift))
    if not streams:
        raise ValueError("A normalized flight needs material sources")
    total_mass = sum(s[0] for s in streams)
    for i in range(samples):
        time = t * Q(2 * i + 1, 2 * samples)
        weights = []
        for m, b, inverse_gamma2, separation, drift in streams:
            r = tuple(a + time * v for a, v in zip(separation, drift))
            # Proper retarded distance for a uniform source at simultaneous separation r.
            rho2 = dot(r, r) + dot(r, b) ** 2 / inverse_gamma2
            lower = root_bounds(d * d / rho2, DISTANCE_SCALE)[0]
            weights.append((m * lower / total_mass, b))
        yield weights


def record(sources, start, probe, duration, clearance, samples=64):
    """Five bytes at each midpoint, reusable for contiguous sets of time bins.

    Sources give rest mass, initial position and coasting velocity. The physical
    preparation includes all retarded events that influence the path.
    """
    data = bytearray()
    for weights in _samples(sources, start, probe, duration, clearance, samples):
        strength = sum(w for w, _ in weights)
        data.append(min(255, 256 * strength // 1))
        # If all weights rounded to zero, any admitted work direction fits the bound.
        record_bytes, _ = packet.encode(weights if strength else [(1, REST)])
        data.extend(record_bytes)
    return bytes(data)


def average(data, probe):
    """Read the flight-mean weak work in units of total rest mass / clearance."""
    if not isinstance(data, bytes) or len(data) == 0 or len(data) % 5:
        raise ValueError("A flight needs a nonempty sequence of five-byte samples")
    total = Q(0)
    for i in range(0, len(data), 5):
        normalized_weight = Q(2 * data[i] + 1, 512)
        total += normalized_weight * packet.read(data[i + 1 : i + 5], probe)
    return total / (len(data) // 5)


def _integration_error(duration, clearance, samples):
    t, d = _window(duration, clearance, samples)
    s, p = packet.SOURCE_SPEED, packet.PROBE_SPEED
    # gamma_s <= 1/(1-s²) for all admitted sources.
    quadrature = MAX_WORK * (s + p) * t / ((1 - s * s) * 4 * d * samples)
    return MAX_WORK / DISTANCE_SCALE + quadrature


def error_bound(duration, clearance, samples=64):
    direction = packet.bound()
    amplitude = (MAX_WORK + direction) / 512
    return direction + amplitude + _integration_error(duration, clearance, samples)


def final_code(sources, start, probe, duration, clearance, samples=256):
    """One seven-bit index for the prespecified mean over the entire flight."""
    p = velocity(probe, packet.PROBE_SPEED)
    kernel = {}
    summed = Q(0)
    for mixture in _samples(sources, start, p, duration, clearance, samples):
        for strength, b in mixture:
            if b not in kernel:
                kernel[b] = weight(b, p)
            summed += strength * kernel[b]
    return min(127, (128 * summed) // (samples * MAX_WORK))


def final_read(code):
    if type(code) is not int or not 0 <= code < 128:
        raise ValueError("The final flight reading requires a seven-bit index")
    return MAX_WORK * Q(2 * code + 1, 256)


def final_error(duration, clearance, samples=256):
    return MAX_WORK / 256 + _integration_error(duration, clearance, samples)


def static_symmetric_pair(fraction):
    """Local source strength for two rest masses along, or across, a probe line.

    Each pair has the same masses at opposite unit distances from the initial
    event. Return strengths relative to their common initial value.
    """
    x = rational(fraction)
    if not 0 <= x < 1:
        raise ValueError(
            "Place the second station between the midpoint and the nearer mass"
        )
    return 1 / (1 - x * x), root_bounds(1 / (1 + x * x), 10**20)
