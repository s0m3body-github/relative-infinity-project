"""Characteristic splitting without spectral input. Negative stages expand the stencil too."""
from math import cos, sin, pi
import numpy as np
from numba import njit
from synthesis.consolidation.returns.pattern.compact.balls.wave import soliton

STEPS = {"second": (1,), "fourth": (1, 1, 1, 1, -2, 1, 1, 1, 1)}
SITES = (24, 36, 48, 60)


def validate_steps(seq, scheme):
    if (not seq or sum(seq) <= 0 or list(seq) != list(reversed(seq))
            or any(type(s) is not int or s == 0 for s in seq)
            or (scheme == "fourth" and sum(s**3 for s in seq) != 0)):
        raise ValueError("Invalid splitting")


@njit
def kick(a, b, d):
    x = d*(b.real*b.real+b.imag*b.imag)
    y = d*(a.real*a.real+a.imag*a.imag)
    return a*complex(cos(x), sin(x)), b*complex(cos(y), sin(y))


@njit
def advance(u, v, radius, seq, m):
    # Inside a step both mass rotations have the same sign. Across the
    # streaming boundary combine adjacent nonlinear rotations exactly.
    p, q = np.zeros_like(u), np.zeros_like(v)
    centre = len(u)//2
    d = .5*seq[0]/m
    c, s = cos(d), -1j*sin(d)
    for j in range(centre-radius, centre+radius+1):
        a, b = kick(u[j], v[j], d)
        u[j], v[j] = c*a+s*b, s*a+c*b
    for it in range(len(seq)):
        shift = seq[it]
        radius += abs(shift)
        nxt = seq[it+1] if it+1 < len(seq) else 0
        e = .5*nxt/m
        g, f = cos(e), -1j*sin(e)
        if centre-radius < 2:
            raise ValueError("Stencil touches boundary")
        for j in range(centre-radius, centre+radius+1):
            a, b = u[j-shift], v[j+shift]
            a, b = c*a+s*b, s*a+c*b
            a, b = kick(a, b, d+e)
            p[j], q[j] = g*a+f*b, f*a+g*b
        u, v, p, q = p, q, u, v
        d, c, s = e, g, f
    return u, v, radius


def windows(rho, m, initial, side, simpson):
    row = []
    for x in SITES:
        mid = len(rho)//2+side*m*x
        q = rho[mid-12*m:mid+12*m+1]
        if len(q) != 24*m+1:
            raise ValueError("Window outside grid")
        if simpson:
            val = (q[0]+q[-1]+4*q[1:-1:2].sum()+2*q[2:-1:2].sum())/3
        else:
            val = q[1:-1].sum()+(q[0]+q[-1])/2
        row.append(float(val/(m*initial)))
    return row


def trial(scheme, m, index, stop=600):
    """index is in pi/32, zero selects an exact translating-wave control."""
    seq = STEPS[scheme]
    validate_steps(seq, scheme)
    if stop <= 0 or m < 1 or stop*m % sum(seq):
        raise ValueError("Unaligned duration")
    radius = m*(16 if index else 96)
    end = max(73*m, radius + stop*m//sum(seq)*sum(map(abs, seq))) + 4
    x = np.arange(-end, end+1, dtype=float)/m
    if index:
        def bump(t):
            out = np.zeros_like(t)
            within = np.abs(t) < 4
            out[within] = np.exp(16/(t[within]**2-16))
            return out
        core = bump(x)
        norm = np.sqrt(.8*m/(core**2).sum())
        pair = bump(x+12) + bump(x-12)
        u = norm*(core + .5*complex(cos(index*pi/32), sin(index*pi/32))*pair)
        v = u.copy()
    else:
        u, v = soliton(0, x)
        u[np.abs(x)>96] = v[np.abs(x)>96] = 0.
    initial = float((np.abs(u)**2+np.abs(v)**2).sum()/m)
    start, drift, symmetry = 0, 0., 0.
    snapshots = []
    for t in ((150, 300, 450, 600) if stop == 600 else (stop,)):
        count, rest = divmod((t-start)*m, sum(seq))
        if rest:
            raise ValueError("Unaligned sample")
        u, v, radius = advance(u, v, radius, np.tile(seq, count), m)
        start = t
        rho = np.abs(u)**2 + np.abs(v)**2
        if not np.all(np.isfinite(rho)):
            raise ArithmeticError("Nonfinite field")
        drift = max(drift, abs(float(rho.sum()/m)-initial))
        if index:
            a, b, c, d = [windows(rho, m, initial, sign, rule)
                          for rule in (True, False) for sign in (1, -1)]
            symmetry = max(symmetry, max(abs(i-j) for i, j in zip(a+c, b+d)))
            snapshots.append(dict(time=t, right=a, left=b, trap=c, trap_left=d))
    flags = []
    if drift >= 1e-8 or symmetry >= 1e-9 or (index and abs(initial-2.4) > 1e-10):
        flags.append("charge or reflection")
    row = dict(scheme=scheme, m=m, phase32=index, initial=initial, drift=drift,
               symmetry=symmetry, snapshots=snapshots, flags=flags)
    if not index:
        a, b = soliton(stop, x)
        row["relative"] = float(np.sqrt((np.abs(a-u)**2+np.abs(b-v)**2).sum()/(m*initial)))
    return row
