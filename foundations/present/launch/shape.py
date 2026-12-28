"""Sample just across a moving edge. The two-width decoder has no speed or phase input."""
from math import acosh, atan2, hypot, sqrt
from .radar import Return, reports


def witnessed(previous, now, level, tick, n):
    """The packet keeps one previous complex sample as well as occupancy.

    A return actually leaves the crossing cell at the new tick. Correct only its
    inferred event coordinates here. The launch tag is unchanged along the ray.
    """
    for p in reports(previous, now, level, tick, n):
        j = len(now)//2 + p.station*(192*n-round((p.received-p.sent)*n/2))
        old, new = previous[j+p.station], now[j]
        a, b = abs(old)**2, abs(new)**2
        back = (level-b)/(a-b)
        sample = new+back*(old-new)
        yield Return(p.station, p.sent, p.received-2*back/n, p.enters,
                     atan2(sample.imag, sample.real))


def width(a, span, r):
    z = (2*a*a/r-1)/sqrt(1-4*a*a)
    return span*acosh(max(1., z))/a


def independent(v, high, wide, narrow):
    """Solve the two contour equations before reading the other instruments."""
    if not (0 < high < .5 and 0 < narrow < wide):
        return None
    lo, hi = sqrt(high-high*high), .5-1e-12
    ratio = narrow/wide
    if width(hi, 1, high) < ratio*width(hi, 1, high/2):
        return None
    for _ in range(50):
        a = (lo+hi)/2
        if width(a, 1, high) < ratio*width(a, 1, high/2):
            lo = a
        else:
            hi = a
    a = (lo+hi)/2
    span = wide/width(a, 1., high/2)
    u = hypot(v, span)
    return dict(a=a, span=span, u=u, rate=sqrt(1-a*a)*span/u,
                middle=width(a, span, .75*high))


def transfer(fits, high):
    lo, mid, hi = fits
    if not lo or not hi:
        return None
    v = (lo["v"]+hi["v"])/2
    guess = independent(v, high, lo["width"], hi["width"])
    if guess is None:
        return None
    return dict(**guess, v=v, measured_rate=hi["rate"], measured_width=hi["width"],
                rate_error=hi["rate"]/guess["rate"]-1,
                width_error=mid["width"]/guess["middle"]-1 if mid else None,
                speed_split=hi["v"]-lo["v"])
