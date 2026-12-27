"""Coherent local conversion on a triple. The observer retains just one spin."""
from math import acosh, ceil, exp, sinh
import numpy as np
from scipy.special import jv
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import expm_multiply
from .. import collision as c
from .. import phase as p
from .. import node as b


def expansion(low, high, times):
    mid, scale = (high+low)/2, (high-low)/2
    times = np.asarray(times)
    x = float(max(abs(times))*scale)
    degree = ceil(1.15*x+45+3*x**(1/3))
    order = np.arange(degree+1)[:, None]
    coeff = 2.*(-1j)**(order % 4)*jv(order, scale*times)*np.exp(-1j*mid*times)
    coeff[0] /= 2
    alpha = acosh((degree+1)/x)
    tail = 2*exp(x*sinh(alpha)-(degree+1)*alpha)/(1-exp(-alpha))
    return mid, scale, coeff, tail


def shifted(z, shift, times):
    v = b.potential(len(z), "plain")
    v[0, 0] += shift
    mid, scale, coeff, tail = expansion(v.min()-6, v.max()+6, times)
    first = (c.H(z, v, 1)-mid*z)/scale
    result = coeff[0, :, None, None]*z+coeff[1, :, None, None]*first
    c.recurrence(z.copy(), first, v, 1, mid, scale, coeff, result)
    return result, tail


def evolve(z, h, times, one=None):
    if one is None and not h:
        x, err = shifted(z, 0., times)
        return (x, np.zeros_like(x)), err
    minus, e0 = shifted(z if one is None else z+one, -h, times)
    plus, e1 = shifted(z if one is None else z-one, h, times)
    return ((minus+plus)*.5, (minus-plus)*.5), max(e0, e1)


def direct_check(n, h):
    # Independent labelled coordinates and both coupled internal configurations.
    dim = n*n
    mat = lil_matrix((2*dim, 2*dim))
    for spin in range(2):
        for r in range(n):
            for s in range(n):
                j = spin*dim+r*n+s
                mat[j, j] = -2*((r == 0)+(s == 0)+(r == s))
                if r == s == 0:
                    mat[j, (1-spin)*dim] = -h
                for a, b1 in ((1, 0), (0, 1), (1, 1)):
                    for t in (1, -1):
                        mat[j, spin*dim+((r+a*t) % n)*n+(s+b1*t) % n] = -1
    inp = np.exp(1j*np.arange(2*dim)**2).reshape(2, n, n)/np.sqrt(2*dim)
    out, _ = evolve(inp[0], h, [1.71], inp[1])
    ref = expm_multiply(-1.71j*mat.tocsr(), inp.ravel())
    return float(np.linalg.norm(ref-np.asarray(out).ravel()))


def collect(z, reverse=False):
    # Axes are carrier position, carrier spin, bus spin, then any spectator state.
    # This is the exact circuit in a sector containing one tagged carrier.
    f = z.copy()
    sites = range(len(f)-1, -1, -1) if reverse else range(len(f))
    for site in sites:
        f[site] = f[site].swapaxes(0, 1).copy()
    return f


def extract_check(n):
    z = np.exp(1j*np.arange(12*n)**2).reshape(n, 2, 2, 3)/np.sqrt(12*n)
    y = collect(z)
    return max(float(np.linalg.norm(y-z.swapaxes(1, 2))),
               float(np.linalg.norm(collect(y, True)-z)))


def readings(x, y, v, modes):
    # x and y multiply orthogonal visitor states. Trace them before reading M.
    p0, p1 = c.norm2(x), c.norm2(y)
    e = sum(float(np.vdot(a, c.H(a, v, 1)).real) for a in (x, y))
    r0 = p.numbers(x, modes)
    r1 = p.numbers(y, modes)
    return dict(mark=p1, norm=p0+p1, energy_free_of_link=e,
                link_overlap=float((x[0, 0].conj()*y[0, 0]).real),
                contact=r0["contact"]+r1["contact"], triple=r0["triple"]+r1["triple"],
                projected=r0["projected"]+r1["projected"],
                separated=r0["separated"]+r1["separated"], marked_pair=r1["separated"],
                echo_copy=p0*p0+p1*p1)


def trial(n, t, theta, h, check=False):
    a, prep = b.clean(n, theta, t)
    (out, marked), err = evolve(a, h, [t, 1.5*t, 2*t])
    modes = c.orbitals(n, -2.)
    pot = b.potential(n, "plain")
    rows = []
    audit = dict(tail=err, dark=0., invariant=0., fringe=0., collection=extract_check(5))
    for x, y in [(a, np.zeros_like(a)), *zip(out, marked, strict=True)]:
        row = {}
        for label, sign in (("even", 1), ("odd", -1)):
            data = readings((x+sign*p.reflect(x))/np.sqrt(2),
                            (y+sign*p.reflect(y))/np.sqrt(2), pot, modes)
            data["energy"] = data["energy_free_of_link"]-2*h*data["link_overlap"]
            row[label] = data
            audit["invariant"] = max(audit["invariant"], abs(1-data["norm"]),
                                     abs(data["energy"]-(rows or [row])[0][label]["energy"]))
        row["held"] = c.norm2((y+np.exp(1j*.7)*p.reflect(y))/np.sqrt(2))
        audit["fringe"] = max(audit["fringe"], abs(row["held"]-row["even"]["mark"]*np.cos(.35)**2))
        audit["dark"] = max(audit["dark"], np.sqrt(row["odd"]["mark"]))
        rows.append(row)
    if check:
        (x, y), _ = evolve(out[-1], h, [-2*t], marked[-1])
        audit["reverse"] = np.sqrt(c.norm2(x[0]-a)+c.norm2(y[0]))
    return dict(n=n, t=t, theta=theta, h=h, trace=rows, prep=prep, checks=audit,
                flags=[k for k, v in audit.items() if v > 2e-10])
