"""Separate parameter constraints from the analytic controls, costs and examples."""
from math import hypot, sqrt

from . import kinematics, links, search


def ion():
    # Botermann et al. Table I, MHz, same transition order as the parity case.
    p, a, r, s = 777210326.98, 384225534.98, 546455143., 546474960.7
    speed = (p/r-a/s)/(p/r+a/s)
    ratio = sqrt((p/r)*(a/s))
    width = ratio*hypot(1.25/p, 1.6/a, .43/r, .43/s)/2
    measured = ratio-1
    return dict(speed=speed, product_minus_one_ppb=measured*1e9, sigma_ppb=width*1e9,
                matter_coefficient=[(measured+sign*2*width)/speed**2 for sign in (-1, 1)],
                signed_ppb={str(x): 1e9*(x*speed**2-measured) for x in (0., .01, -.01)},
                unresolved=["ruler", "offset"])


def report():
    return dict(links=search.compare(), controls=links.controls(), boosts=kinematics.compare(),
                lithium=ion(), static=search.static_map())
