"""An externally activated spherical source and a local one-excitation clock."""
from functools import lru_cache
from math import ceil, pi
import numpy as np
from scipy.special import j0, roots_legendre

from . import odd

A, R = 8., 30.
RISES = (2, 32, 128)
MODELS = ("free", "shared", "aligned")
ORDERS = (384, 768)
GAIN = .001


@lru_cache(None)
def rule(order):
    x, w = roots_legendre(order)
    return (x+1)/2, w/2


def ramp(t, tau):
    return .5-.5*np.cos(pi*np.clip(t/tau, 0., 1.))


def primitive(t, tau):
    y = np.clip(t, 0., tau)
    return (y-tau/pi*np.sin(pi*y/tau))/2+np.maximum(0., t-tau)


def response(gaps, tau, start, duration, order):
    """Mean of the retarded radial variable over one exposure, or an endpoint."""
    nodes, weights = rule(order)
    end = start+duration
    result = np.zeros(len(gaps))
    for sign, edge in ((1, R-A), (-1, R+A)):
        if end <= edge:
            continue
        knots = sorted({edge, end, *(v for v in (start, start-tau, end-tau) if edge < v < end)})
        for left, right in zip(knots, knots[1:]):
            s = left+(right-left)*nodes
            if duration:
                window = (primitive(end-s, tau)-primitive(start-s, tau))/duration
            else:
                window = ramp(end-s, tau)
            kernel = j0(np.outer(gaps, np.sqrt((s-edge)*(s+edge))))
            result += sign*(right-left)*(kernel@(window*weights))/(2*A)
    return result


def self_green(mu, radius):
    return radius if mu == 0 else -np.expm1(-2*mu*radius)/(2*mu)


def spectrum(mu, tau):
    """Independent sine-transform energy. Return the high-frequency tail bound."""
    cutoff = 64.
    n = ceil(cutoff*(2*A+tau)/(2*pi))
    t, w = rule(12)
    k = (np.arange(n)[:, None]+t)*(cutoff/n)
    omega = np.hypot(k, mu)
    x = omega*tau
    # Shifted sinc form includes the removable value at x=pi.
    filter2 = (pi/4*(np.sinc((x-pi)/(2*pi))+np.sinc((x+pi)/(2*pi))))**2
    energy = cutoff/n/(pi*A*A)*np.sum((np.sin(k*A)/omega)**2*filter2*w)
    tail = pi**3/(5*A*A*tau**4*cutoff**5*(1-(pi/(tau*cutoff))**2)**2)
    return energy, tail


def work(mu, tau, order):
    # External parameter work on field plus source interaction, in single-mode units.
    x, w = rule(order)
    parameter = 0.
    for sign, edge in ((1, 0.), (-1, 2*A)):
        if tau <= edge:
            continue
        s = edge+(tau-edge)*x
        y = pi*s/tau
        correlation = (1+np.cos(y)-(pi-y)*np.sin(y)/2)/4
        parameter -= sign*(tau-edge)/(2*A*A)*(
            w@(j0(mu*np.sqrt((s-edge)*(s+edge)))*correlation))
    static = self_green(mu, A)/(2*A*A)
    spectral, tail = spectrum(mu, tau)
    gain = 1. if mu*tau <= pi else min(1., pi**2/((mu*tau)**2-pi**2))
    bound = static*gain**2
    return dict(gap=mu, parameter=parameter, static=static, excess=static+parameter,
                spectral=spectral, tail=tail, bound=bound)


def measure(phase, start_gap, end_gap, gate="active"):
    """Evolve two material rails and flip a degenerate memory on the lower rail."""
    if gate not in ("active", "identity", "blocked"):
        raise ValueError(gate)
    bit, pulse = [], []
    balance = number = 0.
    state = np.array([1., np.exp(-1j*phase)])/np.sqrt(2)
    for k in range(4):
        z = (1j)**k
        mixer = np.array([[1., z], [1., -z]])/np.sqrt(2)
        rails = state if gate == "blocked" else mixer@state
        record = np.outer(rails, [1., 0.])
        record[0] = record[0, ::-1].copy()
        if gate == "identity":
            record[1] = record[1, ::-1].copy()
        population = abs(record)**2
        amount = end_gap*(abs(rails[1])**2-.5)
        pulse.append(amount)
        bit.append(population[:, 1].sum())
        budget = start_gap/2+(end_gap-start_gap)/2+amount
        balance = max(balance, abs(budget-end_gap*population[1].sum()))
        number = max(number, abs(population.sum()-1))
    return dict(bit=bit, preparation=start_gap/2, level_work=(end_gap-start_gap)/2,
                mixer=pulse, balance=balance, number=number)


def read(bit):
    a, b, c, d = bit
    z = complex(a-c, b-d)
    if abs(z) < .95:
        raise ValueError("unresolved record")
    return float(np.angle(z))


def window(label, start, length, gaps, tau, order, matrix, m, held, target, limits):
    field = response(gaps, tau, start, length, order)
    response_m = matrix@field
    before, after = [matrix@response(gaps, tau, t, 0., order) for t in (start, start+length)]
    pairs = []
    flags = []
    for j in (0, 2, 4):
        base = m[j+1]-m[j]
        flat = measure(base*length, base, base)
        records, inferred = [], []
        for gain in (GAIN, GAIN/2):
            strength = gain/R
            first = base-strength*(before[j+1]-before[j])
            last = base-strength*(after[j+1]-after[j])
            phase = length*(base-strength*(response_m[j+1]-response_m[j]))
            if max(abs(phase), abs(base*length)) >= pi or min(first, last) <= 0.:
                flags.append("branch")
            entry = measure(phase, first, last)
            delta = read(flat["bit"])-read(entry["bit"])
            inferred.append(delta/(length*base*strength*m[held]))
            if max(entry["balance"], entry["number"]) >= 1e-10:
                flags.append("gate")
            records.append(entry)
        exact = (response_m[j+1]-response_m[j])/(base*m[held])
        error = abs(inferred[0]-target[j//2])
        if max(abs(v-exact) for v in inferred) > 1e-6:
            flags.append("phase")
        if label == "prior" and abs(inferred[0]) > 1e-8:
            flags.append("precursor")
        if label in ("late", "later") and error > limits[j//2]+1e-7:
            flags.append("envelope")
        pairs.append(dict(gap=base, flat=flat["bit"], pulses=records, beat=inferred,
                          exact=exact, error=error))
    return dict(label=label, start=start, length=length, modes=field.tolist(), pairs=pairs, flags=flags)


def trial(kind, variant, tau, held, order):
    _, m, q, gaps, u = odd.model(kind, 3, "base", "fine", variant == "shared")
    if variant == "aligned":
        even, difference = odd.split(q)
        q = even+.01*difference
    projected = q@u
    factors = 7*projected*projected[held]
    coeff = (factors[1::2]-factors[::2])/(m[1::2]-m[::2])[:, None]/m[held]
    static = np.array([1. if not mu else np.exp(-mu*R)*np.sinh(mu*A)/(mu*A) for mu in gaps])
    target = coeff@static
    source_work = [work(mu, tau, order) for mu in gaps]
    limits = []
    flags = []
    for mu, row in zip(gaps, source_work):
        if (abs(row["excess"]-row["spectral"]) > row["tail"]+1e-10 or
                row["excess"] < -1e-10 or row["excess"] > row["bound"]+1e-10):
            flags.append("work")
        # For a massless wave the compact radial pulse has passed completely.
        limits.append(np.sqrt(2*row["bound"]*self_green(mu, R))*min(1., 2/(mu*64)) if mu else 0.)
    envelope = abs(coeff)@limits
    cases = [("prior", 0., 20.), ("crossing", R-A, tau+2*A),
             ("late", R+A+tau, 64.), ("later", R+A+tau+64., 64.)]
    rows = {}
    for label, start, duration in cases:
        row = window(label, start, duration, gaps, tau, order, factors, m, held, target, envelope)
        expected = {"prior": 0., "crossing": .5, "late": 1., "later": 1.}[label]
        if abs(row["modes"][gaps.argmin()]-expected) > 1e-10:
            flags.append("massless")
        flags.extend(row["flags"])
        rows[label] = row
    if variant == "shared" and tau == 128:
        if max(envelope) >= .01:
            flags.append("shared-bound")
        if max(p["error"] for label in ("late", "later") for p in rows[label]["pairs"]) >= .01:
            flags.append("shared-signal")
    totals = {key: GAIN*factors[held]@np.array([w[key] for w in source_work])
              for key in ("parameter", "excess", "static", "bound")}
    return dict(kind=kind, variant=variant, tau=tau, held=held, order=order,
                mass=m[held], gain=GAIN, static=static.tolist(), work=source_work,
                support=totals, coefficients=coeff.tolist(), limits=limits, target=target.tolist(),
                envelope=envelope.tolist(), windows=rows, flags=flags)
