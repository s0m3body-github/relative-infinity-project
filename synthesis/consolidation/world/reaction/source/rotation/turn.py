"""Planar deformation, retarded shear and the torque of a cubic grid."""
from math import pi, sqrt, tau
import numpy as np
from .. import links, release as r

# Fraction of the squared tensor on the diagonal, in the two principal directions.
FRACTIONS = {"axis": (1., 0.), "face": (.75, 0.), "body": (1/3, 1/3)}
OMEGA = r.OMEGA


def indices(n):
    m = n//2
    a = np.arange(m+1)
    j, k = np.tril_indices(m+1)
    count = (a+1)*(a+2)//2
    x = np.repeat(a, count)
    y, z = [np.concatenate([v[:i] for i in count]) for v in (j, k)]
    w = np.full(m+1, 2.)
    w[[0, -1]] = 1.
    mult = w[x]*w[y]*w[z]*np.where(x == z, 1., np.where((x == y) | (y == z), 3., 6.))
    return x, y, z, mult


def density(n, width, shape):
    if shape == "product":
        u = r.window(n, width)
        return u[:,None,None]*u[None,:,None]*u[None,None,:]
    if not width or shape != "sphere":
        raise ValueError("compact radial density required")
    i = np.arange(n)
    v = (np.minimum(i, n-i)*width/n)**2
    f = np.maximum(0., 1.-(v[:,None,None]+v[None,:,None]+v[None,None,:]))**3
    return f/f.sum()


def profile(n, width, shape, x, y, z):
    if shape == "product":
        f = abs(np.fft.rfft(r.window(n, width)))**2
        return f[x]*f[y]*f[z]
    # Even reflection along each axis is the real inverse FFT times n.
    m = n//2+1
    v = (np.arange(m)*width/n)**2
    f = np.maximum(0., 1.-(v[:,None,None]+v[None,:,None]+v[None,None,:]))**3
    for axis in range(3):
        f = np.fft.irfft(f, n=n, axis=axis, norm="forward").take(np.arange(m), axis=axis)
    return (f[x,y,z]/f[0,0,0])**2


def reference(width, shape, order):
    if shape == "product":
        return np.array([r.factor(k, width, order) for k in r.SECTORS])
    if not width or shape != "sphere":
        raise ValueError("unknown source")
    z, w = np.polynomial.legendre.leggauss(order)
    u = (1+z)/2
    v = w*u*u*(1-u*u)**3
    amp = v@np.sinc(OMEGA*u/(width*pi))/v.sum()
    return np.full(2, amp**2)


def modes(n, width, shape, placement, alpha):
    x, y, z, mult = indices(n)
    weight = tau*mult*profile(n, width, shape, x, y, z)
    weight[0] = 0.
    p = 4*np.sin(np.arange(n//2+1)*pi/n)**2
    P = p[x]+p[y]+p[z]
    g = [n*n*p[i]*links.factor(p[i], P, alpha)**2 for i in (x, y, z)]
    lam = sum(g)
    for u in g:
        u[1:] /= lam[1:]
    d = (1+sum(u*u for u in g))/4
    # Square the two half-site interpolants on the shifted stress axes.
    filt = {"old": np.ones_like(p), "pair": 1-p/4, "four": (1-p/4)*(1+p/8)**2}[placement]
    u, v, w = g
    o = ((w+u*v)*filt[x]*filt[y]+(v+u*w)*filt[x]*filt[z]+(u+v*w)*filt[y]*filt[z])/3
    return lam, weight*d, weight*o


def pair(modes, normal):
    lam, d, o = modes
    return (lam, *(h*d+(1-h)*o for h in FRACTIONS[normal]))


def coupling(pair_modes, n, a):
    lam, b, c = pair_modes
    limit = 4*(n*a)**2
    total = np.array([b.sum(), c.sum()])
    field = 1.-lam.max()/limit
    if field <= 0:
        return total, float(field), None
    scale = limit/(limit-lam)
    return total, float(field), np.array([b@scale, c@scale])


def kernel(pair_modes, dt, count):
    """Sine propagator with K[0]=0, K[1]=sum of the weights."""
    lam, b, c = pair_modes
    weights = np.array([b, c, np.sqrt(b*c)])
    op = 2-dt**2*lam
    prev, now = np.zeros_like(lam), np.ones_like(lam)
    out = np.zeros((3, count+1))
    for k in range(1, count+1):
        out[:,k] = weights@now
        prev, now = now, op*now-prev
    return out


def starts():
    s = sqrt(.5)
    # Each entry gives the held tensor, then the impulse in units of M omega.
    return np.array([((1,0),(0,0)), ((0,1),(0,0)), ((1,0),(0,1)), ((1,0),(0,-1)),
                     ((s,s),(0,0)), ((s,s),(-s,s)), ((s,s),(s,-s))]).T


def histories(dt, mass, inertia, k):
    count = k.shape[1]-1
    # Two independent fundamental solutions per principal direction.
    x = np.zeros((count+1, 2, 2))
    x[0,:,0] = 1.
    v = np.zeros((count, 2, 2))
    acc = np.zeros_like(v)
    tail = 2*k[:2,1:-1]-k[:2,2:]-k[:2,:-2]
    for j in range(count):
        force = -mass*OMEGA**2*x[j]
        if j == 0:
            force[:,1] += mass*OMEGA/dt
        else:
            force -= np.einsum("it,tih->ih", tail[:,:j], acc[j-1::-1])
        acc[j] = force/inertia[:,None]
        v[j] = v[j-1]+dt*acc[j] if j else dt*acc[j]
        x[j+1] = x[j]+dt*v[j]
    # Retarded fields contracted with the squared and mixed couplings.
    def wave(mixed):
        f = np.zeros_like(x)
        for i in range(2):
            for h in range(2):
                f[:,i,h] = dt**2*np.convolve(k[2 if mixed else i], acc[:,i,h])[:count+1]
        return f
    initial = starts()
    return [np.einsum("tih,ihp->tip", u, initial) for u in (x, v, acc, wave(False), wave(True))]


def cross(x, y):
    return x[:,0]*y[:,1]-x[:,1]*y[:,0]


def response(modes, n, a, mass, *, prepared=None, paths=False):
    dt = 1/(n*a)
    total, field, cost = coupling(modes, n, a)
    inertia = mass-total
    out = dict(inertia=inertia.tolist(), field=field)
    if inertia.min() <= 0:
        return dict(out, status="inertia")
    if field <= 0:
        return dict(out, status="field")
    margin = 1.-(dt*OMEGA/2)**2-cost/mass
    out["margin"] = margin.tolist()
    if margin.min() <= 0:
        return dict(out, status="step")
    bins = r.cycle_weights(n, a)
    nt = bins.shape[1]
    k = kernel(modes, dt, nt) if prepared is None else prepared
    x, v, acc, y, mix = histories(dt, mass, inertia, k)
    dy, dm = np.diff(y, axis=0)/dt, np.diff(mix, axis=0)/dt
    prev = np.zeros_like(dy)
    prev[1:] = dy[:-1]
    # Twice energy in units M omega^2 and axial charge in units 2 M omega.
    dot = lambda u, w: (u*w).sum(axis=1)
    E = dot(x[:-1], x[1:])+dot(v, v)/OMEGA**2
    Ef = dt*np.cumsum(dot(acc, dy+prev), axis=0)/(mass*OMEGA**2)
    Ec = -2*dot(v, dy)/(mass*OMEGA**2)
    J = cross(x[:-1], v)/OMEGA
    Jf = dt*np.cumsum(cross(mix[:-1], acc), axis=0)/(mass*OMEGA)
    Jc = -(cross(x[:-1], dy)+cross(mix[:-1], v))/(mass*OMEGA)
    source = starts()[:,1][None,:,:]
    E0 = dot(x[:1], x[:1])+dot(source, v[:1])/OMEGA
    J0 = cross(x[:1], source)
    torque = dt*cross(v, dm-dy)/(mass*OMEGA)
    change = np.zeros_like(torque)
    change[1:] = np.cumsum(torque[:-1], axis=0)
    total_J = J+Jf+Jc
    def peak(u):
        return float(np.max(abs(u)))
    # End-point Wronskian from two accelerations and the odd sine propagator.
    odd = np.r_[-k[2,nt-1:0:-1], k[2,:nt]]
    last = np.array([odd@np.correlate(acc[:,1,i], acc[:,0,i], "full") for i in range(E.shape[1])])
    last *= dt**3/(mass*OMEGA)
    error = dict(energy=peak(E+Ef+Ec-E0), torque=peak(total_J-J0-change),
                 reversal=max(peak(E[:,2]-E[:,3]), peak(total_J[:,2]+total_J[:,3])),
                 wronskian=peak(last-Jf[-1]))
    def describe(i):
        cycles = bins@np.stack([z[:,i] for z in (E, J, Ef, Jf, Ec, Jc)], axis=1)
        rates = []
        for u, w in zip(cycles[:-1,:2], cycles[1:,:2]):
            rates.append([float(8*np.log(p/q)) if p*q > 0 else None for p,q in zip(u,w)])
        drift = total_J[:,i]-J0[0,i]
        return dict(cycles=cycles.tolist(), rates=rates, injection=[float(E0[0,i]),float(J0[0,i])],
                    change=peak(drift), final=float(drift[-1]), induced=peak(J[:,i]-J0[0,i]),
                    without_cross=peak(drift-Jc[:,i]))
    for i, key in enumerate(("first","second","positive","negative","tilted_rest","forward","reverse")):
        out[key] = describe(i)
    if paths:
        out.update(q=x, acc=acc, velocity=v, angular=total_J, energy=E+Ef+Ec)
    return dict(out, status="ok", error=error)
