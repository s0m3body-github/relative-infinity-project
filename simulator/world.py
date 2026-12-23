"""One conserved energy account. Geometric units, c = G = 1.

Local motion is relative to the supported frame. The binary approximation
uses asymptotic time, positive masses in seconds and a stationary Kepler orbit.
No measurement tables or experiment-specific switches belong here.
"""
from cmath import rect
from dataclasses import dataclass
from math import cos, expm1, fsum, hypot, isfinite, log1p, pi, remainder, sin, sqrt, tau


def _tag(beta):
    if not abs(beta) < 1:
        raise ValueError("the clock must be timelike")
    return sqrt((1-beta)*(1+beta))


@dataclass(frozen=True)
class Frame:
    """Stationary spherical exterior at u = M/r, with isotropic r."""
    u: float

    def __post_init__(self):
        if not 0 <= self.u < 2:
            raise ValueError("outside the isotropic exterior chart")

    @property
    def rod(self):
        return (1+self.u/2)**2

    @property
    def speed(self):
        return (1-self.u/2)/(1+self.u/2)**3

    def energy(self, mass, momentum):
        """Conserved energy, with canonical coordinate momentum."""
        return self.speed*hypot(self.rod*mass, momentum)

    def clock(self, beta=0.):
        """Rest-tag derivative of energy at fixed momentum."""
        return self.energy(1, 0)*_tag(beta)

    def shift_from(self, other, beta=0., other_beta=0.):
        """Clock ratio minus one, including shifts below machine epsilon."""
        _tag(beta)
        _tag(other_beta)
        d = other.u-self.u
        return expm1(
            log1p(d/(2-other.u)) + log1p(d/(2+self.u))
            + .5*log1p((other_beta-beta)*(other_beta+beta)/
                       ((1-other_beta)*(1+other_beta))))


def transfer(now, stored, turns):
    """Two equal arrivals. Read the stored planar shear in the current axes."""
    return (now + rect(1., 2*tau*remainder(turns, 1))*stored)/2


@dataclass(frozen=True)
class Orbit:
    m1: float
    m2: float
    period: float
    e: float = 0.

    def __post_init__(self):
        if not (all(x > 0 and isfinite(x) for x in (self.m1,self.m2,self.period))
                and 0 <= self.e < 1):
            raise ValueError("positive masses and period, bound ellipse required")

    @property
    def crossing(self):
        return 2*((self.m1+self.m2)*(self.period/tau)**2)**(1/3)

    def current(self, turns):
        """Dimensionless planar and orthonormal axial shear in inertial axes."""
        e = self.e
        m = tau*remainder(turns, 1)
        lo, hi, E = -pi, pi, m
        for _ in range(64):
            r = E-e*sin(E)-m
            if abs(r) <= 2.e-15:
                break
            if r < 0:
                lo = E
            else:
                hi = E
            t = E-r/(1-e*cos(E))
            E = t if lo < t < hi else (lo+hi)/2
        else:
            raise ArithmeticError("unresolved Kepler phase")
        direction = complex(cos(E)-e,sqrt(1-e*e)*sin(E))/(1-e*cos(E))
        u = 1+e*direction.real
        a = -e*direction.imag*u*u
        return direction**2*complex(a,-4*u**3), a/sqrt(3)

    def emission(self, turns):
        lag = self.crossing/self.period
        now, z = self.current(turns)
        stored, old_z = self.current(turns-lag)
        return transfer(now, stored, lag), (z+old_z)/2

    @property
    def _mean_work(self):
        x = self.e**2
        return 16*(1-x)**1.5*(1+x*(73/24+x*37/96))

    def power_ratio(self, samples=4096):
        """Circular fixed point, otherwise midpoint integration over a period."""
        if not self.e:
            return 1.
        if samples < 32 or samples*(1-self.e)**1.5 < 32:
            raise ValueError("refine the time sampling near pericentre")
        values = (self.emission((j+.5)/samples) for j in range(samples))
        return fsum(abs(q)**2+z*z for q,z in values)/(samples*self._mean_work)

    def rate(self, spin_inertia=0., *, samples=4096):
        """Period derivative from outgoing energy and orbital work.

        spin_inertia is the externally specified part following circular
        rotation (length cubed). No eccentric tidal feedback law is assumed.
        """
        if not 0 <= spin_inertia < float('inf') or (self.e and spin_inertia):
            raise ValueError("unsupported mechanical load")
        mass = self.m1+self.m2
        mu = self.m1*self.m2/mass
        a = self.crossing/2
        omega = tau/self.period
        work = mu*mass/(2*a) - 1.5*spin_inertia*omega**2
        if work <= 0:
            raise ValueError("unstable orbital response")
        scale = mu*a*a*omega**3/(1-self.e**2)**2.5
        flux = (2/5)*scale**2*self._mean_work*self.power_ratio(samples)
        return -1.5*self.period*flux/work
