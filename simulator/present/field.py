"""An autonomous local field. Only preparation and comparison use travelling profiles."""
from math import acos, acosh, cos, hypot, pi, sqrt
from cmath import phase
import numpy as np


def reference(v, u, a):
    """a sets the rest frequency, u the matter characteristic speed."""
    if not abs(v) < u <= 1 or not 0 < a < .5:
        raise ValueError("outside travelling branch")
    w = sqrt(1-a*a)
    s = sqrt(1-4*a*a)
    f = sqrt(1-(v/u)**2)
    width = u*acosh(2+1/s)/a
    return dict(rate=f, width=f*width, omega=w, slope=-w*v/(u*u*f),
                threshold=a*a/(1+s), rest=width, round=f*f/(1-v*v))


def profile(x, t, v, u, a):
    r = reference(v, u, a)
    z = (x-v*t)/(u*r["rate"])
    amp = np.sqrt(2*a*a/(1+sqrt(1-4*a*a)*np.cosh(2*a*z)))
    return amp*np.exp(1j*(r["omega"]*t/r["rate"]+r["slope"]*x))


def advance(previous, now, h, u):
    """One pitch per tick. The two neighbouring values and two on-site values suffice."""
    density = now.real**2+now.imag**2
    neighbours = np.roll(now, 1)+np.roll(now, -1)
    restoring = 1+.5*h*h*(1-2*density+3*density**2)
    return (2*(1-u*u)*now+u*u*neighbours)/restoring-previous


def weak(n, u):
    """Independent small-amplitude wave, starting at its turning point."""
    h, k = 1/n, 24*pi/64
    x = np.arange(-64*n, 64*n)*h
    peak = 1e-8*np.exp(1j*k*x)
    # Symmetric past and future at the turning point.
    plus = advance(np.zeros_like(peak), peak, h, u)/2
    measured = acos(float(np.vdot(peak, plus).real/np.vdot(peak, peak).real))/h
    predicted = acos((1-u*u+u*u*cos(k*h))/(1+h*h/2))/h
    return dict(pitch=h, u=u, k=k, measured=measured, error=abs(measured-predicted),
                continuum_error=measured-hypot(1, u*k))


def cubic(y, z):
    """Evaluate the cubic through samples at -1, 0, 1 and 2."""
    a, b, c, d = y
    return b+z*((c-b)+(z-1)*((a-2*b+c)/2+(z+1)*(d-3*c+3*b-a)/6))


def crossing(y):
    """Zero bracketed by the two central samples. Use the local cubic."""
    lo, hi = 0., 1.
    for _ in range(40):
        m = (lo+hi)/2
        if (cubic(y, m) >= 0) == (y[1] >= 0):
            lo = m
        else:
            hi = m
    return (lo+hi)/2


def trace(wave, threshold, n):
    """Exterior diagnostic. Read both fixed thresholds and the phase at the midpoint."""
    power = wave.real**2+wave.imag**2-threshold
    inside = np.flatnonzero(power >= 0)
    if not len(inside) or inside[-1]-inside[0]+1 != len(inside):
        raise ArithmeticError("lost a single connected body")

    def edge(j):
        return j+crossing(power[j-1:j+3])

    left, right = edge(inside[0]-1), edge(inside[-1])
    centre = (left+right)/2
    j = int(centre)
    y = np.unwrap(np.angle(wave[j-1:j+3]))
    z = centre-j
    slope = (cubic(y, z+.5)-cubic(y, z-.5))*n
    i = int(left)
    p = cubic(np.unwrap(np.angle(wave[i-1:i+3])), left-i)
    return (left/n-64, right/n-64, p, cubic(y, z), slope)


def echo(samples, n):
    """Intersect the two independently sampled edge histories with light rays."""
    t = np.arange(len(samples))/n
    x, y = samples[:, 0], samples[:, 1]
    incoming = x[0]+t-y
    j = int(np.flatnonzero(incoming >= 0)[0])-1
    turn = (j+crossing(incoming[j-1:j+3]))/n
    outgoing = x[0]+2*turn-t-x
    j = int(np.flatnonzero((t > turn) & (outgoing <= 0))[0])-1
    z = crossing(outgoing[j-1:j+3])
    clock = np.unwrap(samples[:, 2])
    return turn, (j+z)/n, cubic(clock[j-1:j+3], z)-clock[0]


def evolve(n, v, u, a):
    """Two slices of matter, one massless probe and a separate diagnostic history."""
    h = 1/n
    r = reference(v, u, a)
    x = np.arange(-64*n, 64*n)*h
    before, wave = [profile(x, t, v, u, a) for t in (-h, 0.)]
    threshold = r["threshold"]
    # Install the emitter on the first occupied site. The probe carries a copy
    # of the launch phase, moves one site per tick and reverses at the first exit.
    site = int(np.flatnonzero(abs(wave)**2 >= threshold)[0])
    memory, direction, probe = wave[site], 1, {}
    samples = [trace(wave, threshold, n)]
    for tick in range(1, 24*n+1):
        before, wave = wave, advance(before, wave, h, u)
        if direction:
            site += direction
            if abs(wave[site])**2 < threshold:
                if direction == 1:
                    direction = -1
                    probe["turn"] = tick*h
                else:
                    probe.update(arrival=tick*h, phase=phase(wave[site]*memory.conjugate()))
                    direction = 0
        samples.append(trace(wave, threshold, n))
    if direction:
        raise ArithmeticError("probe did not return")
    samples = np.asarray(samples)
    turn, arrival, count = echo(samples, n)
    centre = np.unwrap(samples[:, 3])
    observed = dict(width=samples[-1, 1]-samples[-1, 0],
                    rate=(centre[-1]-centre[0])/(24*r["omega"]),
                    slope=samples[-1, 4], round=count/(2*r["omega"]*r["rest"]))
    errors = {k: float(z-r[k]) for k, z in observed.items()}
    probe["wrapped_error"] = phase(np.exp(1j*(probe["phase"]-2*r["omega"]*r["rest"]*r["round"])))
    return dict(n=n, speed=v, u=u, a=a, turn=float(turn), arrival=float(arrival),
                probe=probe, reference=r, errors=errors,
                **{k: float(z) for k, z in observed.items()})
