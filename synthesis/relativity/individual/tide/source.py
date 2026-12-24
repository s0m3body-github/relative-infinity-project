"""Planar shear currents stored in axes read from a local quadrupolar tide."""
from fractions import Fraction as F
from math import cos, isqrt, pi, sin, sqrt

from gravity.compact_binary.strong_fall.moving_shell.stress import exchange
from gravity.compact_binary.strong_fall.moving_shell.stress.delay import material
from gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.overlap import orbits

ZERO = (F(0),)*3
COMMON = ("secondary", "secondary")


def axis(xx, xy, yy):
    """The unit spin-two bearing. Return rationals for exact square lengths."""
    a, b = xx-yy, 2*xy
    d = a*a + b*b
    if not d > 0:
        raise ValueError("unresolved tidal direction")
    if isinstance(d, (int, F)):
        length = F(isqrt(d.numerator), isqrt(d.denominator))
        if length*length == d:
            return F(a)/length, F(b)/length
    return a/sqrt(d), b/sqrt(d)


def encode(current, bearing):
    x, y, z = current
    a, b = bearing
    return x*a + y*b, y*a - x*b, z


def decode(current, bearing):
    a, b = bearing
    return encode(current, (a, -b))


def norm2(current):
    x, y, z = current
    return x*x + y*y + 3*z*z


def matrix(current):
    x, y, z = current
    return ((x+z, y, 0), (y, z-x, 0), (0, 0, -2*z))


def history(taps, inputs):
    """Exact finite two-stream replay. One component per old scalar line."""
    if len(taps) < 2:
        raise ValueError("the line requires at least one link")
    empty = (F(0),)*(len(taps)-1)
    lines = [(empty, empty)]*3
    previous = F(0)
    out = []
    for current, bearing in inputs:
        if sum(v*v for v in bearing) != 1:
            raise ValueError("non-unit bearing")
        drive = encode(current, bearing)
        near = [taps[0]*x + l[0] for x, (_,l) in zip(drive, lines, strict=True)]
        far = [taps[-1]*x + r[-1] for x, (r,_) in zip(drive, lines, strict=True)]
        updated = [material.line_step(taps,r,l,x) for x,(r,l) in zip(drive,lines,strict=True)]
        lines = [(r,l) for r,l,_,_ in updated]
        work, flux = [sum(w*row[k] for w,row in zip((1,1,3),updated,strict=True))
                      for k in (2,3)]
        energy = sum(w*sum(x*x for x in r+l) for w,(r,l) in zip((1,1,3),lines,strict=True))/2
        if work != energy-previous+flux or 2*flux != norm2(near)+norm2(far):
            raise ArithmeticError("unbalanced contact work")
        previous = energy
        out.append(dict(work=work, energy=energy, flux=flux,
                        near=decode(near,bearing), far=decode(far,bearing)))
    return out


def circular(period, masses, radii, spin, profiles=COMMON, inertia=(.2,.2)):
    """Read the three contacts, then charge their outgoing work to the orbit."""
    m1,m2 = masses
    total = m1+m2
    omega = 2*pi/period
    weights = (.75, m2/(4*total), m1/(4*total))
    delays = [orbits.dynamical(m,r)*orbits.load(key)[3]
              for m,r,key in zip(masses,radii,profiles,strict=True)]
    rates = {}
    for law, turn in (("fixed",0), ("tidal",1), ("reversed",-1)):
        emitted = [0.,0.,0.]
        for wt, tau in zip(weights,(0.,*delays),strict=True):
            c, s = cos(-omega*tau), sin(-omega*tau)
            # - (n t^T + t n^T) from the circular Kepler current.
            j = (2*s*c, s*s-c*c, 0.)
            x, y = cos(-turn*omega*tau), sin(-turn*omega*tau)
            a = axis(3*x*x-1, 3*x*y, 3*y*y-1)
            for k, v in enumerate(encode(j,a)):
                emitted[k] += wt*v
        rates[law+"_power"] = norm2(emitted)
    # Independent angular quadrature from the two outgoing transverse shears.
    work = float(exchange.mean_flux(matrix((0,-1,0))))
    M = total*material.SOLAR_TIME
    mu = m1*m2/total*material.SOLAR_TIME
    sep = (M/omega**2)**(1/3)
    moment = sum(k*m*material.SOLAR_TIME*(r*material.SOLAR_RADIUS)**2
                 for k,m,r in zip(inertia,masses,radii,strict=True))
    derivative = mu*M/(2*sep**2) - 1.5*spin*moment*omega**2/sep
    if derivative <= 0 or not 0 <= spin <= 1:
        raise ValueError("orbital response outside its domain")
    luminosity = work*(4*mu*sep**2*omega**3)**2
    for law in ("fixed","tidal","reversed"):
        rates[law] = -1.e12*1.5*period*luminosity*rates[law+"_power"]/(sep*derivative)
    return dict(weights=weights, seconds=delays, separation_s=sep, **rates)
