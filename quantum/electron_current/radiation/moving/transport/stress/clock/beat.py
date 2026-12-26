"""Even relative waves, a switched preparation and an explicit receiver."""
from math import pi
import numpy as np
from scipy.linalg import eigh

from ..rule import PAIR
from .poles import stationary


def inner(a, b):
    return (a.conj()*b).sum(axis=0)


def peak(x):
    return float(np.max(np.abs(x)))


def propagate(matrix, duration, state):
    energies, u = eigh(matrix)
    phase = np.exp(-1j*duration*energies)
    return u@(phase[:, None]*(u.T@state))


class Pair:
    """Store states in the two complete energy bases in the exchange sectors."""

    def __init__(self, length, pitch, eta):
        count = round(length/pitch)
        assert count*pitch == length and count % 2 == 0
        t = 2*pi*np.arange(count//2+1)/count
        a, b = [np.hypot(m, PAIR.symbol(t)/pitch) for m in PAIR.masses]
        diag = (a+b)**2
        f = PAIR.filter(t)*np.sqrt((1/a+1/b)/length)
        f[[0, -1]] /= np.sqrt(2)
        self.strength = 1/np.sum(f**2/(diag-PAIR.rest**2))
        self.n = len(t)
        self.residual = 0.
        waves, energies = [], []
        for sign in (1, -1):
            matrix = np.diag(diag)-self.strength*(1+sign*eta)*np.outer(f, f)
            values, u = eigh(matrix)
            if not 0 < values[0] < diag[0] <= values[1]:
                raise ValueError("unresolved bound mode")
            u[:, 0] *= np.sign(u[0, 0])
            self.residual = max(self.residual, peak(matrix@u[:, 0]-values[0]*u[:, 0]))
            waves.append(u)
            energies.append(np.sqrt(values))
        self.energy = np.concatenate(energies)
        self.gap = self.energy[self.n]-self.energy[0]
        self.cross = waves[0].T@waves[1]
        self.visibility = self.cross[0, 0]

    def channel(self):
        eye = np.eye(self.n)
        return .5*np.block([[eye, self.cross], [self.cross.T, eye]])

    def population(self, wave):
        lo, hi = np.split(wave, 2)
        return .5*inner(wave, wave).real+inner(lo, self.cross@hi).real

    def coherent(self, phase=0.):
        x = np.zeros(2*self.n, complex)
        x[[0, self.n]] = [1., np.exp(1j*phase)]
        return x/np.sqrt(2)

    def evolve(self, wave, times):
        return wave[:, None]*np.exp(-1j*self.energy[:, None]*times)

    def prepare(self, duration):
        x = np.eye(2*self.n, 1)
        bias = (2*self.channel()-np.eye(2*self.n))*(pi/(4*duration))
        out = propagate(np.diag(self.energy)+bias, duration, x)
        populations = abs(out[:, 0])**2
        bound = populations[[0, self.n]]
        on, off = bias[0, 0], -inner(out, bias@out)[0].real
        err = self.energy@populations-self.energy[0]-on-off
        return out[:, 0], dict(bound=bound.tolist(), leakage=1-sum(bound),
                               on=on, off=off, balance=abs(err))


def readout(pair, duration, area, identity=False):
    """Evolve both eigenchannels of receiver sigma_x. Never sample to set a gate."""
    times = np.arange(8)*stationary(.01)["period"]/8
    waves = {"coherent": pair.coherent()}
    biases = {}
    for d in (4, 40):
        key = f"pulse{d}"
        waves[key], biases[key] = pair.prepare(d)
    states = np.hstack([pair.evolve(x, times) for x in waves.values()])
    p = np.eye(len(pair.energy)) if identity else pair.channel()
    w = (area/duration)*p
    h = np.diag(pair.energy)
    plus, minus = [propagate(h+j*w, duration, states) for j in (1, -1)]
    a, b = (plus+minus)/2, (plus-minus)/2
    # Switch-on work vanishes in the blank. The off switch can recover energy.
    off = -2*inner(a, w@b).real
    populations = abs(a)**2+abs(b)**2
    imbalance = pair.energy@(populations-abs(states)**2)-off
    free = np.exp(-1j*pair.energy[:, None]*duration)*states
    loss = 1-abs(inner(free, a))**2-abs(inner(free, b))**2
    pre = pair.population(states)
    acquired = inner(b, b).real
    coherence = (a[0]*a[pair.n].conj()+b[0]*b[pair.n].conj())
    leakage = 1-populations[0]-populations[pair.n]
    data = dict(before=pre, stored=acquired, off=off, leakage=leakage,
                coherence=abs(coherence), infidelity=loss)
    trials = {key: {k: v[i*8:(i+1)*8].tolist() for k, v in data.items()}
              for i, key in enumerate(waves)}
    spread = [float(np.ptp(x)) for x in acquired.reshape(-1, 8)]
    norm = peak(populations.sum(axis=0)-1)
    balance = max(peak(imbalance), *(x["balance"] for x in biases.values()))
    error = peak(acquired-np.sin(area)**2*(1 if identity else pre))
    mean_error = peak(acquired.reshape(-1, 8).mean(axis=1)-.5)
    flags = []
    if any(min(x["bound"]) <= .48 or x["leakage"] >= .001 for x in biases.values()):
        flags.append("bias")
    if norm >= 1e-8 or balance >= 1e-8:
        flags.append("balance")
    if error >= .005 or ((identity or not area) and max(spread) > 1e-9):
        flags.append("exposure")
    if area == pi/2 and not identity and (min(spread) <= .98 or mean_error >= .001):
        flags.append("full")
    return dict(trials=trials, preparation=biases, contact=duration, area=area,
                identity=identity, norm=norm, balance=balance, error=error,
                mean_error=mean_error, range=min(spread), disturbance=peak(loss), flags=flags)
