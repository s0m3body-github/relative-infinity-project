"""Static neutral transmission, positive-energy clock evolution and a physical blank."""
from math import pi
import numpy as np
from scipy.linalg import eigh
from ..beat import inner, peak, propagate
from ..poles import PAIR, B
from .certificate import MASSES
from . import source

# (number of charged species, held source, charged index of receiver, drive)
CASES = {
    "tuned20": (2, 0, 0, "critical"),
    "tuned35": (2, 0, 1, "critical"),
    "swap20": (2, 2, 0, "critical"),
    "swap35": (2, 2, 1, "critical"),
    "forward20": (2, 0, 0, "regular"),
    "forward35": (2, 0, 1, "regular"),
    "third80": (3, 0, 2, "critical"),
    "common80": (3, None, 2, "density"),
    **{"scale"+a[-2:]: (3, None, i, "scale") for i, a in enumerate(MASSES)},
}
GRIDS = {"short1": (256, 1.), "short2": (256, .5),
         "long1": (512, 1.), "long2": (512, .5)}
STEPS = (0., -2e-5, 2e-5, -1e-5, 1e-5)


def contrast(p):
    a, b, c, d = p
    return complex(a-c, b-d)


def phase(initial, final):
    z, w = contrast(initial), contrast(final)
    if min(abs(z), abs(w)) < 1e-9:
        raise ValueError("no resolved fringe")
    return float(np.angle(w/z))


def settings(key):
    count, held, i, mode = CASES[key]
    a = float(MASSES[i])
    if held is None:
        return a, None if mode == "scale" else np.ones(3)
    c = source.catalogue(count)
    return a, source.fields(c, mode == "critical")[held, [i, -2, -1]]


def perturb(a, slopes, eps):
    if slopes is None:
        scale = np.exp(2*eps)
        return scale*np.array([a*a, B*B, B*B]), scale
    return np.array([a*a, B*B, B*B])+eps*slopes, 1.


def kinetic(length, pitch, a2, b2):
    count = round(length/pitch)
    if count*pitch != length or count % 2:
        raise ValueError("use an even grid")
    t = 2*pi*np.arange(count//2+1)/count
    k2 = (PAIR.symbol(t)/pitch)**2
    a, b = np.sqrt(a2+k2), np.sqrt(b2+k2)
    f = PAIR.filter(t)*np.sqrt((1/a+1/b)/length)
    f[[0, -1]] /= np.sqrt(2)
    return (a+b)**2, f


def calibrate(grid):
    d, f = kinetic(*grid, *(m**2 for m in PAIR.masses))
    return 1/np.sum(f**2/(d-PAIR.rest**2))


def sectors(grid, strength, masses, scale):
    energies, waves = [], []
    for b2, j in zip(masses[1:], (1, -1)):
        d, f = kinetic(*grid, masses[0], b2)
        eigen, u = eigh(np.diag(d)-strength*scale*(1+j*.01)*np.outer(f, f))
        if not 0 < eigen[0] < d[0] <= eigen[1]:
            raise ArithmeticError("lost isolated pole")
        u[:, 0] *= np.sign(u[0, 0])
        waves.append(u)
        energies.append(np.sqrt(eigen))
    return np.concatenate(energies), waves


def pulse(energy, waves, states, area, identity=False):
    """Evolve under H + area P_A tensor sigma_x for one time unit."""
    eye = np.eye(len(waves[0]))
    cross = waves[0].T@waves[1]
    projector = .5*np.block([[eye, cross], [cross.T, eye]])
    w = area*(np.eye(len(energy)) if identity else projector)
    h = np.diag(energy)
    plus, minus = [propagate(h+j*w, 1., states) for j in (1, -1)]
    a, b = (plus+minus)/2, (plus-minus)/2
    stored = inner(b, b).real
    populations = abs(a)**2+abs(b)**2
    off = -2*inner(a, w@b).real
    free = np.exp(-1j*energy[:, None])*states
    loss = 1-abs(inner(free, a))**2-abs(inner(free, b))**2
    audit = dict(norm=peak(populations.sum(axis=0)-1), off=peak(off),
                 balance=peak(energy@(populations-abs(states)**2)-off),
                 leakage=peak(1-populations[0]-populations[len(eye)]), loss=peak(loss))
    return stored, audit


def trial(flat, active, area=pi/2, identity=False):
    base, initial = flat
    energy, waves = active
    n = len(waves[0])
    t = pi/(2*(base[n]-base[0]))
    # First four columns use the old state after a sudden switch. The second
    # four start in the two dressed bound modes. No pulse depends on a reading.
    states = np.zeros((2*n, 8), complex)
    for j in range(2):
        phases = np.exp(1j*j*np.arange(4)*pi/2)/np.sqrt(2)
        states[j*n:(j+1)*n, :4] = np.outer(waves[j].T@initial[j][:, 0], phases)
        states[j*n, 4:] = phases
    work = energy@(abs(states[:, 0])**2)-(base[0]+base[n])/2
    free = np.exp(-1j*t*energy[:, None])*states
    stored, audit = pulse(energy, waves, np.hstack((states, free)), area, identity)
    return dict(masses=[energy[0], energy[n]], work=work, audit=audit,
                records=stored.reshape(2, 2, 4).transpose(1, 0, 2).tolist())


def inactive():
    grid = (128, 1.)
    flat = sectors(grid, calibrate(grid), *perturb(.20, None, 0.))
    flags, controls = [], {}
    for key, area, identity, target in (("blank", 0., False, 0.), ("identity", pi/2, True, 1.)):
        row = trial(flat, flat, area, identity)
        error = peak(np.array(row["records"])-target)
        if error >= 1e-9 or max(abs(contrast(v)) for p in row["records"] for v in p) >= 1e-9:
            flags.append(key)
        controls[key] = error
    return dict(errors=controls, flags=flags)


def normalized(values):
    base, lo, hi, left, right = values
    estimates = [(hi-lo)/(4e-5*base), (right-left)/(2e-5*base)]
    return [*estimates, (4*estimates[1]-estimates[0])/3]


def run(key, size):
    grid = GRIDS[size]
    a, slopes = settings(key)
    strength = calibrate(grid)
    flat = sectors(grid, strength, *perturb(a, slopes, 0.))
    rows = []
    for eps in STEPS:
        active = sectors(grid, strength, *perturb(a, slopes, eps)) if eps else flat
        rows.append(dict(eps=eps, **trial(flat, active)))
    flags = []
    fringe = min(abs(contrast(v)) for r in rows for p in r["records"] for v in p)
    if fringe <= .95:
        flags.append("contrast")
    for test in ("norm", "balance"):
        if max(r["audit"][test] for r in rows) >= 1e-8:
            flags.append(test)
    mean = normalized([m+n for m, n in (r["masses"] for r in rows)])
    measurements = {"stationary": [n-m for m, n in (r["masses"] for r in rows)]}
    for i, name in enumerate(("sudden", "dressed")):
        measurements[name] = [phase(*r["records"][i]) for r in rows]
    rates = {k: normalized(v) for k, v in measurements.items()}
    ratios = {k: [r/a for r, a in zip(v, mean)] for k, v in rates.items()}
    return dict(grid=grid, strength=strength, slopes=None if slopes is None else slopes.tolist(),
                duration=pi/(2*measurements["stationary"][0]), trials=rows, mean=mean,
                rates=rates, ratios=ratios, fringe=fringe, flags=flags)
