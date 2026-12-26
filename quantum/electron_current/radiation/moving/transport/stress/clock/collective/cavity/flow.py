"""An alternative finite motion with an affine number density and a passive inertia."""
import json
from math import pi
import numpy as np
from scipy.special import beta
from . import cavity as c
from .cavity_study import HERE

CAP = .12


def densities(y, mass):
    z = 1-y*y
    p = z**5/(2*beta(.5, 6))
    ratio = (13/12)*z
    slope = 6.5*y
    total = mass*p*ratio**2/(1-CAP*abs(slope))
    return p, ratio, slope, total


def transport(mass, omega, total, n):
    # Current vanishes at either edge. Integrate inwards on the positive half.
    x, w = c.nodes(n)
    y = np.linspace(0., .999, 1000)
    z = y[:, None]+(1-y[:, None])*x
    p, _, _, cost = densities(z, mass)
    difference = 2*(1-y)*((cost-total*p)@w)
    p, _, _, cost = densities(y, mass)
    ratio = omega*abs(difference)/np.sqrt(total*cost*p)
    return dict(speed=max(ratio), y=y[int(np.argmax(ratio))], center=difference[0])


def field_norm(a, mat, omega, n):
    x, w = c.nodes(n)
    norm = 0.
    for mu, weight in zip(mat["mu"], mat["weight"]):
        value = 0.
        for start, span in ((0., a-2.), (a-2., 4.)):
            u = c.solution(a, start+span*x, mu, omega, n).real
            value += span*(w@u**2)
        if mu:
            tail = c.solution(a, [a+2.], mu, omega, n)[0].real
            value += tail**2/(2*np.sqrt(mu**2-omega**2))
        norm += weight*value
    return norm


def trial(kind, variant, held, a, n):
    key = f"{kind}-{variant}-{held}-{a}-96"
    old = json.loads((HERE/"zeros.json").read_bytes())["results"][key]
    mat = c.material(kind, variant, held)
    k, mass, load = old["root"], mat["mass"], old["real"]
    x, w = c.nodes(n)
    y, w = np.r_[-x, x], 2*np.r_[w, w]
    p, g, d, cost = densities(y, mass)
    total = w@cost
    bare = mass*p*g**2
    inertial = w@bare
    spring = k*k*total+load
    r = a+2*y
    b = field_norm(a, mat, k, n)
    g0, h, h2 = c.shape(a, r)
    errors = [abs(w@p-1), abs(w@g0-1), max(abs(g*p-g0)), max(abs(p*d-h*r)),
              abs((w*p)@d), abs((w*p)@(r*d)-1)]
    emission = np.sinc(2*k*r/pi)
    controls = transport(mass, k, total, n)
    # The leading common source excludes the order-gain field and interaction energy.
    spread = k*k/4*((w*emission)@(total*p-cost))
    colocated = k*k/4*((w*emission)@(total*(cost/total)-cost))
    correction = load/4*((w*emission)@(cost/total))
    flags = []
    if max(errors) > 1e-10 or abs(controls["center"]) > 1e-10 or total <= inertial:
        flags.append("profile")
    if abs(spread) < 1e-9 or abs(colocated) > 1e-14:
        flags.append("storage")
    t = np.arange(128)*2*pi/128
    cosine, double = np.cos(t), np.cos(2*t)
    trials = []
    coeff = (w*h2)@(r*emission)/4
    for amp in (.01, .05, .1):
        disp = amp*cosine
        velocity = -k*amp*np.sin(t)
        factor = 1+disp[:, None]*d
        rho = p*factor
        moving = bare/factor
        support = cost-moving
        inertia = moving@w
        derivative = -(moving*d/factor)@w
        acceleration = -k*k*disp
        residual = (inertia-inertial)*acceleration+.5*derivative*velocity**2
        joint = inertia*acceleration+.5*derivative*velocity**2
        joint += (support@w)*acceleration-.5*derivative*velocity**2+(spring-load)*disp
        material = ((moving+support)@w)*velocity**2/2+spring*disp**2/2
        energy = material+.5*b*(velocity**2+k**2*disp**2)-.5*load*disp**2
        transit = np.max(abs(velocity[:, None]*g/factor))
        def amplitude(x, frequency):
            return 2*np.mean(x*frequency)
        first = amplitude(rho@(w*np.sinc(k*r/pi)), cosine)/amp
        second = amplitude(rho@(w*emission), double)/amp**2
        rigid = amplitude(np.sinc(2*k*(r+disp[:, None])/pi)@(w*g0), double)/amp**2
        harmonic = ((velocity**2)[:, None]*cost+(k*disp)[:, None]**2*total*p)/2
        energy_wave = amplitude(harmonic@(w*emission), double)/amp**2
        record = dict(amplitude=amp, margin=min(1+amp*d), speed=transit, passive=np.min(support/cost),
                inertia=max(inertia), residual=max(abs(residual)), joint=max(abs(joint)),
                number=max(abs(rho@w-1)), first=first, second=second, rigid=rigid,
                drift=np.ptp(energy)/max(energy), energy=max(energy), energy_wave=energy_wave)
        if (min(record["margin"], record["passive"]) <= 0 or transit >= 1 or
                max(abs(first), abs(second), record["drift"], record["joint"], abs(energy_wave-spread)) > 1e-10
                or record["residual"] <= 1e-10):
            flags.append("motion")
        trials.append(record)
    limit = (4*trials[1]["rigid"]-trials[2]["rigid"])/3
    if abs(limit-coeff) > 1e-7 or abs(trials[0]["rigid"]-coeff) > 1e-6:
        flags.append("rigid")
    return dict(parent=key, n=n, root=k, mass=mass, load=load, total=total, bare=inertial,
                spring=spring, norm=b, errors=errors, adverse=1-6.5*.18, spread=spread,
                colocated=colocated, correction=correction, rigid=coeff, limit=limit,
                trials=trials, flags=flags, **controls)
