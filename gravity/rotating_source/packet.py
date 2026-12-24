"""A two-byte source description for the two measured force magnitudes."""

from fractions import Fraction as F
from math import comb

from gravity.static_fields.compare_static_gravity import root_bounds
from .model import ROOT_SCALE, centre, nominal
from .moments import rounded, scale
from .survey import survey_errors, survey_limits

# Independent rectangular coding ranges for the pair and triple, in kg m^h.
SPAN = {2: F(1, 100), 3: F(1, 200)}


def encode(s):
    words = []
    for h, r in ((2, s.pair_radius), (3, s.triple_radius)):
        moment = h * s.slug_mass * r**h
        if not 0 <= moment < SPAN[h]:
            raise ValueError("Source moment outside this packet's physical range")
        words.append(int(256 * moment / SPAN[h]))
    return bytes(words)


def decoded_moment(words, h):
    if not isinstance(words, bytes) or len(words) != 2 or h not in SPAN:
        raise ValueError("Use the two source bytes and harmonic 2 or 3")
    return SPAN[h] * (2 * words[h - 2] + 1) / 512


def gain(h, s):
    """Peak pN per unit source moment. Only the surveyed baseline, mirror mass and G enter."""
    square = s.rho**2 + s.z**2
    rlo, rhi = root_bounds(square, ROOT_SCALE)
    u = s.rho**2 / square
    d, err = centre(F(1), s.azimuth_deg, F(0))
    a, b = d[0] - err, d[0] + err
    cos2 = (0 if a <= 0 <= b else min(a * a, b * b)), min(F(1), max(a * a, b * b))
    lo, hi = scale(cos2, (2 * h + 1) * u * ((2 * h + 1) * u - 2 * h))
    lo = root_bounds(h * h + lo, ROOT_SCALE)[0]
    hi = root_bounds(h * h + hi, ROOT_SCALE)[1]
    factor = (
        2
        * s.G
        * s.mirror_mass
        * 10**12
        * F(comb(2 * h, h), 4**h)
        * s.rho ** (h - 1)
        / square**h
    )
    return rounded((factor * lo / rhi, factor * hi / rlo), 10**20)


def decode(words, h, s=None):
    value = decoded_moment(words, h)
    return scale(gain(h, nominal() if s is None else s), value)


def packet_bound(h):
    lo, hi = survey_limits()
    r = hi.pair_radius if h == 2 else hi.triple_radius
    if h * hi.slug_mass * r**h >= SPAN[h]:
        raise ValueError("The survey box exceeds the representable range")
    # u <= 1, |cos(phi)| <= 1 imply a square-root factor at most h+1.
    gain_upper = (
        2
        * hi.G
        * hi.mirror_mass
        * 10**12
        * F(comb(2 * h, h), 4**h)
        * (h + 1)
        / lo.rho ** (h + 2)
    )
    minimum_u = lo.rho**2 / (lo.rho**2 + hi.z**2)
    if minimum_u * (2 * h + 1) < 2 * h:
        raise ValueError(
            "This decoder precision bound uses a square-root factor at least h"
        )
    _, direction_error = centre(F(1), lo.azimuth_deg, F(0))
    # Squaring the direction cosine gives width <= 4*error here. The last
    # terms include outward rounding of the roots, gain, and displayed midpoint.
    root_width = 4 * direction_error * (2 * h + 1) / (2 * h) + F(2, ROOT_SCALE)
    relative_width = root_width / h + 2 / (lo.rho * ROOT_SCALE)
    decoder_width = (
        gain_upper * SPAN[h] * relative_width + 2 * SPAN[h] / 10**20 + F(1, 10**13)
    )
    error = survey_errors(h)[h] + gain_upper * SPAN[h] / 512 + decoder_width
    return rounded((0, error), 10**12)[1]
