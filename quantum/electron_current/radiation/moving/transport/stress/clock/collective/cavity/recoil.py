"""Fourth-order radial evolution with a reciprocal spring and explicit energy checks."""
from pathlib import Path
from math import sqrt
import json
import numpy as np
from scipy.sparse import block_diag, bmat, csr_matrix, diags
from . import cavity as c

HERE = Path(__file__).parent
PITCH = (8, 16, 32)
MODES = ("kick", "prepared", "oneway", "detuned")
TIME, WALL = 128, 160
ENERGY = 5e-5
A = 8
RADII = (2, 30)
WINDOWS = ((0, 2), (0, 64), (47, 64))


def generator(mat, spring, dx, r):
    # Odd extension about both Dirichlet walls.
    dim = len(r)
    blocks = []
    for mu in mat["mu"]:
        middle = np.full(dim, 30.)
        middle[[0, -1]] -= 1
        blocks.append(diags([1., -16., middle, -16., 1.], [-2, -1, 0, 1, 2],
                            shape=(dim, dim))/(12*dx**2)+diags(np.full(dim, mu**2)))
    field = block_diag(blocks, format="csr")
    drive = np.tile(c.shape(A, r)[1], len(blocks))
    mass = mat["mass"]
    inertia = np.repeat(mat["weight"]*dx, dim)
    support = csr_matrix([[spring/mass]])
    back = csr_matrix(-drive*inertia/mass)
    return (bmat([[support, back], [csr_matrix(-drive[:, None]), field]], format="csr"),
            np.r_[mass, inertia], drive)


def projections(mat):
    m, held = mat["m"], mat["held"]
    p = 7*mat["c"]*mat["c"][held]/m[held]
    mean = (p[1::2]+p[::2])/(m[1::2]+m[::2])[:, None]
    beat = (p[1::2]-p[::2])/(m[1::2]-m[::2])[:, None]
    return mean, beat


def average(values, start, duration, rate):
    sample = values[start*rate:(start+duration)*rate+1]
    return (sample[0]+sample[-1]+4*sample[1::2].sum(axis=0)+2*sample[2:-1:2].sum(axis=0))/(3*duration*rate)


def observe(field, slope, mat, rate, scale):
    mean, beat = projections(mat)
    windows = []
    for start, duration in WINDOWS:
        u = average(field, start, duration, rate)
        v = average(slope, start, duration, rate)
        records = []
        for j, r in enumerate(RADII):
            norm = A**2/(r*scale)
            records.append(dict(radius=r, u=u[j].tolist(), slope=v[j].tolist(),
                                 mean=(norm*(mean@u[j])).tolist(), beat=(norm*(beat@u[j])).tolist(),
                                 inward=(A*norm*(mean@(u[j]/r-v[j]))).tolist()))
        windows.append(dict(start=start, duration=duration, readings=records))
    return windows


def trial(kind, variant, held, mode, n):
    if mode not in MODES:
        raise ValueError(mode)
    key = f"{kind}-{variant}-{held}-8-96"
    reference = json.loads((HERE/"zeros.json").read_bytes())["results"][key]
    mat = c.material(kind, variant, held)
    mass, omega = mat["mass"], reference["root"]
    spring = reference["spring"]
    if mode == "detuned":
        spring += mass*omega**2*(1.05**2-1)
    rate = 2*n
    dx, dt = 1/n, 1/rate
    r = np.arange(1, WALL*n)*dx
    L, weight, drive = generator(mat, spring, dx, r)
    # Use physical u variables with positive mass weights in the energy.
    shape = np.r_[1., np.concatenate([c.solution(A, r, mu, omega).real for mu in mat["mu"]])]
    norm = weight@shape**2
    joint = mode in ("prepared", "detuned")
    velocity = shape.copy()
    if not joint:
        velocity[1:] = 0.
    velocity *= sqrt(2*ENERGY/(weight@velocity**2))
    initial = weight@velocity**2/2
    fraction = (weight@(velocity*shape))**2/(norm*2*initial)
    F = L.copy()
    if mode == "oneway":
        F.data[:F.indptr[1]] *= (F.indices[:F.indptr[1]] == 0)
        F.eliminate_zeros()
    correction = dt*dt/12

    def apply(z):
        f = F@z
        return f-correction*(F@f)

    # Symmetric energy always refers to the reciprocal operator. The deleted
    # row gives a rank-two difference between the two modified operators.
    if mode == "oneway":
        index = L.getrow(0)-F.getrow(0)
        delta = (index-correction*(index@F)).toarray()[0]
        first = L.getcol(0).toarray()[:, 0]
        port = index.toarray()[0]
        active = np.flatnonzero(abs(delta)+abs(first)+abs(port))
        first, delta, port = (v[active] for v in (first, delta, port))
        weighted = weight[active]*first
    trace = np.empty((TIME*rate+1, 1+10*len(mat["mu"])))
    sites = (np.array(RADII)[:, None, None]*n+np.arange(len(mat["mu"]))[None, :, None]*len(r)
             +np.arange(-2, 3)[None, None, :])
    probe = np.r_[0, sites.ravel()]
    prev = np.zeros_like(shape)
    now = dt*(velocity-2*correction*(F@velocity))
    trace[0] = prev[probe]
    start = weight@((now/dt)**2)/2
    drift = closure = missing = 0.
    ledger = []
    for j in range(1, TIME*rate+1):
        trace[j] = now[probe]
        accel = apply(now)
        nxt = 2*now-prev-dt*dt*accel
        if mode == "oneway":
            difference = nxt[active]-prev[active]
            missing += (mass*difference[0]*(delta@now[active])-
                        correction*(difference@weighted)*(port@now[active]))/2
        if j % (rate*8) == 0 or j == 1:
            raw = L@now
            eff = raw-correction*(L@raw)
            vel = (nxt-now)/dt
            kinetic = weight@vel**2/2
            field = weight[1:]@(nxt[1:]*(raw[1:]+drive*now[0]))/2
            elastic = spring*nxt[0]*now[0]/2
            interaction = -weight[1:]@(drive*(nxt[0]*now[1:]+now[0]*nxt[1:]))/2
            stencil = -correction*(weight@(nxt*(L@raw)))/2
            current = kinetic+weight@(nxt*eff)/2
            drift = max(drift, abs(current-start)/start)
            closure = max(closure, abs(current-start-missing)/start,
                          abs(kinetic+elastic+field+interaction+stencil-current)/start)
            ledger.append(dict(t=j/rate, kinetic=kinetic, field=field, spring=elastic,
                               interaction=interaction, stencil=stencil, stored=current, missing=missing))
        prev, now = now, nxt
    t = np.arange(len(trace))/rate
    x = trace[:, 0]
    records = trace[:, 1:].reshape(len(t), 2, len(mat["mu"]), 5)
    field = records[..., 2]
    slope = (records@np.array([1., -8., 0., 8., -1.]))/(12*dx)
    amp = sqrt(2*ENERGY/mass)/omega
    target = np.sin(omega*t)*velocity[0]/omega
    common = field[:, :, int(np.argmin(mat["mu"]))]
    peak = np.max(abs(common), axis=0)
    error = max(abs(target-x))/amp
    leak = peak[1]/peak[0]
    before = np.max(abs(field[t <= 17, 1]))/amp if not joint else None
    predicted = np.array(reference["signed"])[:, 1:]
    wave_error = np.max(abs(field-target[:, None, None]*predicted.T))/amp if mode == "prepared" else None
    flags = []
    if closure >= 1e-8 or abs(initial-ENERGY) > 1e-14:
        flags.append("energy")
    if mode == "oneway" and drift < 1e-8:
        flags.append("lost-deletion")
    if not joint and before > 1e-6:
        flags.append("early")
    if n == max(PITCH):
        if mode == "prepared" and max(leak/.001, error/.01, wave_error/.01) >= 1:
            flags.append("prepared")
        if mode == "detuned" and leak < .001:
            flags.append("detuning")
    # Keep full 1/8-time inputs for the next receiver at the finest pitch.
    save = n == max(PITCH) and mode in ("kick", "prepared")
    stride = rate//8 if save else rate*4
    return dict(parent=key, kind=kind, variant=variant, held=held, mode=mode, n=n, spring=spring,
                initial=initial, start=start, launch=velocity[0], fraction=fraction, norm=norm,
                last=x[-1], amplitude=amp, ledger=ledger, closure=closure, defect=drift, leak=leak,
                sine_error=error, wave_error=wave_error, precursor=before,
                interior=peak[0]/amp, exterior=peak[1]/amp, stride=stride/rate,
                displacement=x[::stride].tolist(), field=field[::stride].tolist(),
                windows=observe(field, slope, mat, rate, amp), flags=flags)
