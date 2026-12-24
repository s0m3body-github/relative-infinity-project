"""Three-dimensional source potential at a signed displacement from the ring axis."""

from functools import cache
from math import asinh, cos, fsum, hypot, radians, sin, sqrt

from .. import phase

ANGLE = radians(85)


def offset_for_clearance(distance, radius):
    """Beam coordinate behind the sector on its bisector, measuring to the nearer end."""
    if distance < radius or radius <= 0:
        raise ValueError('The rear-bisector construction requires a clearance at least the radius.')
    return radius*cos(ANGLE) - sqrt(distance**2 - (radius*sin(ANGLE))**2)


@cache
def sector(x, transverse=0., panels=2):
    """Finite section at a signed horizontal offset. Integrate exactly through the thickness."""
    nodes = []
    area = ANGLE*(phase.OUTER**2 - phase.INNER**2)
    for r, wr in phase.gauss4(phase.INNER, phase.OUTER, 1):
        for theta, wa in phase.gauss4(-ANGLE, ANGLE, panels):
            b = hypot(r*cos(theta)-x, r*sin(theta)-transverse)
            nodes.append((1/b, r*wr*wa/(area*phase.HEIGHT)))

    def kernel(z):
        high, low = z + phase.HEIGHT/2, z - phase.HEIGHT/2
        return fsum(w*(asinh(high*inv_b)-asinh(low*inv_b)) for inv_b,w in nodes)

    return kernel
