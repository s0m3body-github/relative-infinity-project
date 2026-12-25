"""An autonomous storage body, a free reference with two pairs and two probes.

The rail and pair offset belong to each permanent link. Both reference pairs
act on the same position and momentum. All particles are present at time zero.
"""
from math import cos, sin, sqrt, radians
import numpy as np
from simulator import observer_register as law

# Body, blank, reference, source, collector, target. All later rows are writers.
O, B, R, S, C, T = range(6)


def setup(mode):
    return (152 + (32 if mode == "wait" else 0),
            {"late": .5, "early": -.6}.get(mode, 0.),
            47. if mode == "translate" else 0.)


def cuts(mode):
    t, _, _ = setup(mode)
    return np.array([90, 100, 115, 132, t-10, t+7, t+64, t+96], dtype=np.int64)


def prepare(n, k, gain=1., eta=0., mode="nominal"):
    """Build the world. The solver receives just x,p,m,z,edges."""
    if not 0 <= n <= 18 or k not in (1,3):
        raise ValueError("outside the registered grid")
    t, shift, origin = setup(mode)
    v = 1./k
    x = [0., -96., 12., 13.+shift+v*t, 13.+shift-v*t, 22.]
    p = [0., 1., 0., -v, v, 0.]
    m = np.ones(27)
    m[O] = 10.
    z = np.zeros((27,4), complex)
    z[O,0], z[B,0] = 1., -1.
    phase = (-sqrt(255.)+1j)*np.exp(1j*radians(eta))/16
    z[R,:2] = phase*np.array([cos(radians(4)), sin(radians(4))])
    if mode != "dark":
        z[S,3] = sqrt(2.)
    rng = np.random.default_rng(81289 if mode=="jitter" else 41756)
    old = 4.*np.arange(1,19)+rng.uniform(-.45,.45,18)
    new = np.array([118.,122.,126.])+rng.uniform(-.45,.45,3)
    chosen = set(rng.permutation(18)[:n])
    links = []
    for i, t_in in enumerate(np.r_[old,new]):
        j = len(x)
        x.append(-t_in)
        p.append(1.)
        if i >= 18:
            z[j,0] = 1.
        elif i in chosen:
            z[j,0] = sqrt(gain)
        else:
            z[j,:2] = sqrt(.5)
        links.append((0,j,O,0))
    # kind, carrier, recipient, first column of that lane's mode pair.
    for control, edge in (("unreset", (4,B,O,0)), ("noexportread", (4,R,B,0)),
                          ("nosource", (4,R,S,2)), ("nocollector", (4,C,R,2)),
                          ("notarget", (3,C,T,2))):
        if mode != control:
            links.append(edge)
    return np.array(x)+origin, np.array(p), m, z, np.array(links, dtype=np.int64)


@law.njit
def totals(x,p,m,z,edges):
    h = a = 0.
    for j in range(len(x)):
        h += p[j]*p[j]/(2*m[j])
        for k in range(4):
            a += abs(z[j,k])**2
    for row in range(len(edges)):
        kind,i,j,col = edges[row]
        r = x[i]-x[j]
        if abs(r)<1.:
            h += law.profile(r)[0]*law.generator(kind,i,j,z[:,col:])
    return h+a,a


@law.njit
def step(x,p,m,z,edges,h):
    for i in range(len(x)):
        x[i] += .5*h*p[i]/m[i]
    for direction in (1,-1):
        for row in range(len(edges)):
            index = row if direction==1 else len(edges)-1-row
            kind,i,j,col = edges[index]
            if abs(x[i]-x[j])<1.:
                law.interact(kind,i,j,x,p,z[:,col:],.5*h)
    for i in range(len(x)):
        x[i] += .5*h*p[i]/m[i]


@law.njit
def integrate(x,p,m,z,edges,times,size):
    # Observers cannot read this external monitor. No data are fed back.
    out = np.empty((len(times),len(x),6), np.complex128)
    energy,action = totals(x,p,m,z,edges)
    momentum = np.sum(p)
    errors = np.zeros(3)
    # Minimum outward blank speed, closest body separation from t=100,
    # maximum probe-induced reference speed change after t=115.
    monitors = np.array([10.,1.e9,0.])
    refp = 0.
    cut = 0
    for j in range(1,times[-1]*size+1):
        step(x,p,m,z,edges,1./size)
        e,a = totals(x,p,m,z,edges)
        if not np.isfinite(e):
            raise ArithmeticError("nonfinite Hamiltonian")
        errors[0] = max(errors[0],abs(e-energy))
        errors[1] = max(errors[1],abs(np.sum(p)-momentum))
        errors[2] = max(errors[2],abs(a-action))
        if j>=100*size:
            monitors[0] = min(monitors[0],p[B])
            monitors[1] = min(monitors[1],x[B]-x[O])
        if j==115*size:
            refp = p[R]
        if j>=115*size:
            monitors[2] = max(monitors[2],abs(p[R]-refp))
        if j==times[cut]*size:
            out[cut,:,0] = x
            out[cut,:,1] = p
            out[cut,:,2:] = z
            cut += 1
    return out, (energy,momentum,action), errors, monitors
