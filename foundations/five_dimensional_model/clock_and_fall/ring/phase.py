"""Finite weak-field matter-wave phases for the Stanford tungsten sector."""

import csv
from itertools import groupby
from math import copysign, factorial, fsum, hypot, radians, sin, sqrt
from pathlib import Path
from typing import NamedTuple

from gravity.tungsten_phase.apparatus import G, HBAR, K, RECOIL_MASS, gauss4

HERE = Path(__file__).parent
T = 0.82
RECOIL = HBAR * (K / 2) / RECOIL_MASS
MASS = 1.25
GRAVITY = 9.80
# Fig. 1B time-axis ticks and vertex of the source parabola, in PDF points.
APEX_DELAY = T * (368.586 - 360.827) / (360.827 - 317.271)
INNER, OUTER, HEIGHT = .068, .078, .030


def bragg_outputs(input_recoils, order):
    """Outgoing momenta in single-photon recoils relative to the slow resonant entrance."""
    if input_recoils not in (0, 2) or type(order) is not int or order < 2 or order % 2:
        raise ValueError('Use one of the two resonant input ports and an even splitting order.')
    other_port = 2 - input_recoils
    slow, fast = sorted((input_recoils, other_port))
    return slow, fast + (order - 2)


INCOMING_DRIFT = 2*RECOIL
BRAGG_DRIFT = RECOIL*(sum(bragg_outputs(2, 52))-sum(bragg_outputs(0, 52)))/2


class Run(NamedTuple):
    height: float
    number: int
    wide: float
    wide_error: float
    upper: float
    upper_error: float
    lower: float
    lower_error: float


def readings():
    with (HERE / 'fig2.csv').open(newline='') as stream:
        reader = csv.reader(stream)
        next(reader)
        return [Run(float(x), int(n), *map(float, fields)) for x, n, *fields in reader]


def reductions(data):
    """Take the difference in each run, then combine independent runs at each height."""
    groups = []
    for height, same_height in groupby(sorted(data, key=lambda r: r.height), key=lambda r: r.height):
        contrasts, weights = [], []
        for r in same_height:
            contrasts.append(r.wide - (r.upper + r.lower)/2)
            weights.append(1/(r.wide_error**2 + (r.upper_error**2+r.lower_error**2)/4))
        total = fsum(weights)
        groups.append({'height': height, 'beyond': fsum(v*w for v,w in zip(contrasts, weights))/total,
                       'beyond_error': 1/sqrt(total)})
    return groups


def sector_kernel(z):
    """Mass average of inverse distance on the symmetry axis of a uniform annular sector."""
    return fsum(w * 2/(hypot(INNER, z-h) + hypot(OUTER, z-h))
                for h, w in gauss4(-HEIGHT/2, HEIGHT/2, 2)) / HEIGHT


def vertical_gradient(z):
    terms = []
    for y, weight in gauss4(-HEIGHT/2, HEIGHT/2, 2):
        distance = z-y
        inner, outer = hypot(INNER, distance), hypot(OUTER, distance)
        terms.append(-2*weight*distance / ((inner+outer)*inner*outer))
    return fsum(terms)/HEIGHT


def transverse_gradient(z):
    # Positive displacement of the atoms toward the middle of the tungsten arc.
    angle = radians(85)
    integral = fsum(w*v*r*r/(r*r+(z-y)**2)**1.5 for y,v in gauss4(-HEIGHT/2, HEIGHT/2, 2)
                    for r,w in gauss4(INNER, OUTER, 1))
    return 2 * sin(angle)/angle * integral / ((OUTER**2-INNER**2)*HEIGHT)


def phase_quadrature_bounds(panels):
    """Absolute truncation bounds in radians in exact arithmetic at nominal geometry."""
    if type(panels) is not int or panels < 1:
        raise ValueError('Use a positive number of panels.')
    time_radius, height_radius = .003, INNER/2
    max_speed = GRAVITY*(T+abs(APEX_DELAY)) + 30*RECOIL
    assert time_radius*(max_speed+GRAVITY*time_radius/2) < INNER/2
    coefficient = factorial(4)**4/(9*factorial(8)**2)
    kernel_error = coefficient*(2/INNER)*((T/panels/time_radius)**8 + (HEIGHT/2/height_radius)**8)
    wide = 4*(2*T)*RECOIL_MASS*G*MASS/HBAR*kernel_error
    return tuple(wide*factor for factor in (1, 13, 13, 14))


def time_samples(height, panels, delay=APEX_DELAY, baseline=.24, relative_speed=BRAGG_DRIFT):
    w = 26 * RECOIL
    peak = copysign(min(T, max(0., abs(delay)-w/GRAVITY)), delay)
    peak_offset = w*(T-abs(peak)) - GRAVITY*(peak-delay)**2/2
    for u, weight in gauss4(-T, 0., panels) + gauss4(0., T, panels):
        split = w*(T-abs(u))
        middle = height - peak_offset - GRAVITY*(u-delay)**2/2
        yield weight, split, middle, baseline + relative_speed*(u+T)


def arm_phases(height, panels=24, *, potential=sector_kernel, delay=APEX_DELAY,
               baseline=.24, relative_speed=BRAGG_DRIFT):
    """Source-installed minus removed in the archive sign convention. Narrow outputs are ×13."""
    totals = [[], [], []]
    for weight, split, middle, separation in time_samples(height, panels, delay, baseline, relative_speed):
        for terms, centre, half in zip(totals, (middle, middle+split, middle-split),
                                       (split, split/13, split/13)):
            a, b = centre+half, centre-half
            difference = (potential(a)-potential(b)) - (potential(a-separation)-potential(b-separation))
            terms.append(weight*difference)
    strength = -RECOIL_MASS * G * MASS / HBAR
    return tuple(strength*factor*fsum(terms) for factor, terms in zip((1,13,13), totals))
