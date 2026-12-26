"""A causal planar sector of trace-reversed weak-field propagation."""
from math import comb, pi
import numpy as np
from scipy.special import roots_legendre
from scipy.spatial.transform import Rotation
from ..direction import axes

KINDS = ("tensor", "mixed", "trace", "long", "broken")
PITCH = (8, 16, 32)


def encode(energy, momentum, stress, lines):
    return np.r_[energy, lines@momentum, np.einsum("ni,ij,nj->n", lines, stress, lines)]


def decode(a, lines):
    stress = a[..., 7:]
    matrix = 15/2*np.einsum("...n,ni,nj->...ij", stress, lines, lines)/6
    matrix -= 1.5*stress.mean(axis=-1)[..., None, None]*np.eye(3)
    return a[..., 0], a[..., 1:7]@lines/2, matrix


def pair(a, b):
    """Signed exchange at each cell for equal weights on a set of axes."""
    count = (a.shape[-1]-1)//2
    e, f = a[..., 0], b[..., 0]
    x, y = a[..., 1:1+count], b[..., 1:1+count]
    p, q = a[..., 1+count:], b[..., 1+count:]
    u, v = 3*p.mean(axis=-1), 3*q.mean(axis=-1)
    return e*f+u*f+e*v-2*u*v-12*(x*y).mean(axis=-1)+15*(p*q).mean(axis=-1)


def pulse(t, derivative=False):
    a = np.pi/4
    x = a*np.clip(t-2, 0, 4)
    if derivative:
        return 6*a*np.sin(x)**5*np.cos(x)
    return np.sin(x)**6


def profile(z):
    return np.where(abs(z) < 1., np.cos(np.pi*z/2)**6, 0.)


def derivatives(fun, x, h):
    return (fun(x+h)-fun(x-h))/(2*h), (fun(x+2*h)-2*fun(x)+fun(x-2*h))/(4*h*h)


def directions(label, index):
    basis = Rotation.from_rotvec(index*np.array([.213, -.491, .397])).as_matrix()
    x, y, n = basis
    xx, yy, nn = [np.outer(a, a) for a in basis]
    xy = np.outer(x, y)+np.outer(y, x)
    xn = np.outer(x, n)+np.outer(n, x)
    tensor = xx-yy+.5*xy
    m = {"tensor": tensor, "mixed": tensor+.75*xn+.4*nn+.3*(xx+yy),
         "trace": xx+yy, "long": nn, "broken": xn}[label]
    return basis, m


def sources(label, basis, m, lines):
    """Each column multiplies a scalar space-time shape."""
    n = basis[2]
    energy = encode(n@m@n, np.zeros(3), np.zeros((3, 3)), lines)
    current = encode(0., m@n, np.zeros((3, 3)), lines)
    stress = encode(0., np.zeros(3), m, lines)
    if label == "broken":
        energy *= 0.
        stress *= 0.
    return np.array([energy, current, stress])


def projectors(lines, n):
    e, p, s = decode(np.eye(13), lines)
    return np.column_stack((e, p)), np.column_stack((p@n, s@n))


def radiation(history, basis, h, lines):
    forward = np.diff(history, axis=0)/h
    old = h*pair(forward, forward).sum()
    difference = np.diff(forward, axis=0)
    correction = h*pair(difference, difference).sum()/4
    slope = (forward[:-1]+forward[1:])/2
    e, p, m = decode(slope, lines)
    x, y, _ = basis
    plus = x@m@x-y@m@y
    cross = 2*(x@m@y)
    tt = plus**2+cross**2
    primary = pair(slope, slope)
    blank = slope.copy()
    blank[:, 1:7] = 0.
    # Projection commutes with the common componentwise linear update.
    cubic = np.column_stack((e, p, m.diagonal(axis1=1, axis2=2)))
    return dict(flux=h*primary.sum(), tt=h*tt.sum(), minimum=primary.min(),
                old=old, correction=correction,
                no_current=h*pair(blank, blank).sum(), cube=h*pair(cubic, cubic).sum(),
                mismatch=np.max(abs(tt-primary)))


def characteristic(t, z, h):
    center = t[:, None]-4+z
    return (pulse(center+h)-pulse(center-h))@profile(z)/4


def continuum(t):
    z, w = roots_legendre(144)
    return pulse(t[:, None]-4+z, True)@(w*profile(z))/2


def bound(h):
    """Uniform amplitude error / lower bound for the continuum peak."""
    def norm(k, omega):
        if not k:
            return 1.
        return (15+6*2**k+3**k)*omega**k/32
    stencil = 5/8*h**2*norm(3, pi/2)/12
    integral = h**4/720*sum(comb(4, i)*norm(i, pi)*norm(5-i, pi/2) for i in range(5))
    peak = pi/128*(12*15/32-3*5/8)
    return (stencil+integral)/peak


def trial(label, index, pitch):
    h = 1/pitch
    basis, m = directions(label, index)
    lines = axes("icosa")
    pressure = sources(label, basis, m, lines)
    dt, dz = projectors(lines, basis[2])
    z = np.arange(-pitch-2, pitch+3)*h
    time = np.arange(12*pitch+1)*h
    first, second = derivatives(profile, z, h)
    d, dd = derivatives(pulse, time, h)
    center = 14*pitch
    live = slice(center-pitch-2, center+pitch+3)
    sites = [center-4*pitch, center+4*pitch]
    prev = np.zeros((2*center+1, 13))
    now = prev.copy()
    work, divergence, energy = 0., 0., 0.
    readings = []
    for i, t in enumerate(time):
        readings.append(now[sites].copy())
        nxt = -prev
        nxt[1:-1] += now[2:]+now[:-2]
        if 2-2*h <= t <= 6+2*h:
            forcing = np.column_stack((pulse(t)*second, -d[i]*first, dd[i]*profile(z)))@pressure
            nxt[live] += h*h*forcing
            work += h*pair(forcing, (nxt[live]-prev[live])/2).sum()
        change = (nxt[1:-1]-prev[1:-1])@dt+(now[2:]-now[:-2])@dz
        divergence = max(divergence, np.max(abs(change))/(2*h))
        prev, now = now, nxt
    velocity = (now-prev)/h
    energy = h/2*(pair(velocity, velocity).sum()+
                  pair(np.diff(now, axis=0)/h, np.diff(prev, axis=0)/h).sum())
    history = np.array(readings)
    outputs = [radiation(history[:, j], basis, h, lines) for j in (0, 1)]
    net = sum(r["flux"] for r in outputs)
    old = sum(r["old"] for r in outputs)
    correction_error = max(abs(r["old"]-r["flux"]-r["correction"]) for r in outputs)
    balance = max(abs(work-net), abs(work-energy))
    trace = characteristic(time, z, h)
    direct = continuum(time)
    records = np.array([pressure[0]+s*pressure[1]+pressure[2] for s in (-1, 1)])
    exact = np.max(abs(history-trace[:, None, None]*records))
    scale = np.max(abs(direct[:, None, None]*records))
    error = np.max(abs(history-direct[:, None, None]*records))/scale
    before = np.max(abs(history[time < 5-h]))
    flags = []
    if before > 1e-12 or exact > 1e-9 or balance > 1e-8 or correction_error > 1e-10:
        flags.append("transport")
    if error > bound(h) or (pitch == 32 and bound(h) >= .01):
        flags.append("bound")
    if label != "broken":
        if divergence > 1e-8 or max(w["mismatch"] for w in outputs) > 1e-8:
            flags.append("conservation")
        if label in ("trace", "long") and abs(net) > 1e-8:
            flags.append("spurious")
        if label in ("tensor", "mixed") and (net <= 0 or (pitch == 32 and error >= .01)):
            flags.append("radiation")
    elif divergence <= .01 or net >= -.01:
        flags.append("negative-control")
    # Keep both signs at a fixed set of times for independent inspection.
    return dict(kind=label, orientation=index, pitch=pitch, work=work, energy=energy,
                flux=net, old_flux=old, correction_error=correction_error, bound=bound(h),
                balance=balance, constraint=divergence, before=before,
                characteristic=exact, continuum=error, outputs=outputs,
                frame=basis.tolist(), sample=history[::pitch//4].tolist(), flags=flags)
