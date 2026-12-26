"""Leading spin-independent Coulomb pair. All radial distances are in Bohr radii."""
from math import atan, pi, sqrt

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import roots_legendre

ALPHA = .01
TRANSFERS = (0., .25, 1., 2.)


def form(z, mu, fractions, *, power):
    """Keep the printed inverse square (2) and the proposed inverse (1) distinct."""
    if z == 0:
        if power == 2:
            raise ValueError("the printed finite-Q expression has no finite limit")
        return 1/mu-1
    ts = [(z*c/2)**2 for c in fractions]
    h = [(1-atan(sqrt(t))/sqrt(t))/t for t in ts]
    matter = sum(c**3*(3*f-1/(1+t))/(2*t)
                 for c, t, f in zip(fractions, ts, h, strict=True))
    nu = (1-sqrt(ts[0]*ts[1]))/sum(map(sqrt, ts))
    if nu <= 0:
        raise ValueError("outside the comparison branch")
    field = (pi/(4*z)*sum(1/(1+t)**2 for t in ts)
             +4/(z**3*nu**power)*(1-atan(nu)/nu)
             -6/z**2*sum(c*f for c, f in zip(fractions, h, strict=True)))
    return (matter+field)/mu


def compare(z, mass):
    """Independent 1s trace by differentiating the combined denominator and quadrature."""
    c = (1-mass, mass)
    mu = mass*(1-mass)
    if not 0 < z < 4:
        raise ValueError("outside the positive nu branch")
    b = z/2
    x = 1-b*b*mu
    mean = (2*atan(x/b)/x**2-(2-x)*b/(x*(x*x+b*b)))/pi
    nodes, weights = roots_legendre(128)
    theta = pi/2*(1+nodes)
    v = 1+z/4*np.sin(theta)
    shift = z/2*((1+np.cos(theta))/2-c[1])
    direct = float((weights/2)@(v/(v*v+shift*shift)**2))

    def trace(i):
        j = [1/(1+(z*a/2)**2) for a in c]
        charge = sum((a-.5)*t for a, t in zip(c, j, strict=True))
        return (pi/(4*z)*(sum(t*t for t in j)-2*i)-2*charge/z**2)/mu

    return dict(trace=trace(mean), direct=trace(direct),
                candidate=form(z, mu, c, power=1), printed=form(z, mu, c, power=2))


def potential_square(z, x, probability, fractions, densities, order):
    """mu times Fourier transform of <Phi²> for both charges, including self fields."""
    if not z:
        return float(probability@x)
    # Combine the two Coulomb denominators before averaging over the bound pair.
    nodes, w = roots_legendre(order)
    phi = (nodes+1)*pi/2
    cross = 0.
    for angle, a in zip(phi, w, strict=True):
        shift = .5*(1+np.cos(angle))-fractions[1]
        damp = np.exp(-z*x*np.sin(angle)/2)
        cross += a*(probability@(damp*np.sinc(z*x*shift/pi)))
    return float(pi/(2*z)*(sum(densities)-cross))


def solve(mass, mesh, box, transfers=TRANSFERS):
    if not 0 < mass < 1:
        raise ValueError(mass)
    mu = mass*(1-mass)
    fractions = (1-mass, mass)
    x = np.arange(1, box*mesh)/mesh
    # Dirichlet radial equation for u=r psi. The eigensolver gives sum(u²)=1.
    energy, states = eigh_tridiagonal(2.*mesh**2-2/x, np.full(len(x)-1, -float(mesh**2)),
                                        select="i", select_range=(0, 0), lapack_driver="stebz")
    u = states[:, 0]
    probability = u*u
    v = np.pad(u, 1)
    grad = mesh*(v[2:]-v[:-2])/2
    d2 = mesh**2*(v[2:]+v[:-2]-2*u)
    kinetic = ((grad-u/x)**2-u*d2)/2
    # Trace in units mu*alpha². The self contact is subtracted at each charge.
    weights = [c*kinetic-probability/(2*x) for c in fractions]
    trace = float(sum(weights).sum())
    points = []
    for z in transfers:
        phases = [np.sinc(z*x*c/pi) for c in fractions]
        densities = [float(probability@j) for j in phases]
        v2 = potential_square(z, x, probability, fractions, densities, mesh//4)
        # Difference the trace before dividing by Q². Its raw zero is reported.
        if z:
            local = sum(a@(j-1) for a, j in zip(weights, phases, strict=True))/z**2
        else:
            local = -sum(c*c*(a@(x*x)) for a, c in zip(weights, fractions, strict=True))/6
        d = float((v2/2-2*local)/mu)
        values = compare(z, mass) if z else dict(trace=1/mu-1, direct=None,
                                                 candidate=form(z, mu, fractions, power=1), printed=None)
        points.append(dict(z=z, D=d, potential=v2, analytic=values.pop("trace"), **values,
                           density=densities[0], extended=d-8*densities[0]))
    return dict(mass=mass, mu=mu, alpha=ALPHA, box=box, mesh=mesh, energy=float(energy[0]),
                matter=float(kinetic.sum()), field=-float(probability@(1/x)),
                trace=trace, points=points)
