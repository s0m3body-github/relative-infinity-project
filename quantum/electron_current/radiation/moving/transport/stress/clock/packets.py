"""Local pole problem, static support, then free release on a periodic ramp."""
from math import pi
import numpy as np
from scipy.linalg import circulant, eigh
from .poles import A, B, M0, nodes, spatial, energy2, base, stationary


def local(x, eta, v):
    """Solve both contacts at each source value. Differentiate the implicit poles."""
    x = np.asarray(x).reshape(-1)
    scale = np.exp(2*x)
    z, w = nodes(256)
    mass = scale[:, None]*(z*A*A+(1-z)*B*B)
    y = z*(1-z)
    levels, changes = [], []
    for sign in (1, -1):
        mix = sign*eta*np.exp(v*x)
        strength = base()*(scale+mix)
        derivative = base()*(2*scale+v*mix)
        s = M0**2*scale
        for _ in range(16):
            d = mass-y*s[:, None]
            if d.min() <= 0:
                raise ValueError("outside bound channel")
            norm = (w*y/d**2).sum(axis=1)
            step = ((w/d).sum(axis=1)-1/strength)/norm
            s = s-step
            if np.max(abs(step)) < 2e-15:
                break
        else:
            raise ArithmeticError("static pole did not converge")
        m = np.sqrt(s)
        levels.append(m)
        changes.append(((2*mass*w/d**2).sum(axis=1)-derivative/strength**2)/(2*m*norm))
    return np.array(levels), np.array(changes)


def hold(eta, v):
    grid = np.array([0., .002, -.002, .001, -.001])
    mass, derivative = local(grid, eta, v)
    t = stationary(eta)["period"]/4
    state = np.exp(-1j*mass*t)/np.sqrt(2)
    coherence = 2*state[0]*state[1].conj()
    # Two ideal quadratures share a positive visibility, which cancels in atan2.
    phase = np.unwrap(np.angle(coherence))
    records = np.vstack([np.log(mass), phase/phase[0]])
    coarse = (records[:, 1]-records[:, 2])/.004
    fine = (records[:, 3]-records[:, 4])/.002
    slopes = (4*fine-coarse)/3
    gap = mass[1]-mass[0]
    alpha = derivative[:, 0]/mass[:, 0]
    R = (derivative[1, 0]-derivative[0, 0])/gap[0]
    check = max(abs(slopes[:2]-alpha).max(), abs(slopes[2]-R))
    z, w = nodes(32)
    _, changes = local(.004*z-.002, eta, v)
    work = .004*4*pi*w@(changes[1]-changes[0])
    clock = gap[1]-gap[2]
    product = 4*t*abs(alpha[1]-alpha[0])
    identity = 2*pi*abs(R-alpha.mean())/mass[:, 0].mean()
    return dict(eta=eta, v=v, X=grid.tolist(), levels=mass.tolist(), phase=phase.tolist(),
                time=t, alpha=alpha.tolist(), R=R, measured=slopes.tolist(), check=check,
                product=product, identity=identity, minus_work=work, gap_change=clock,
                force_error=abs(work-clock)/abs(clock) if v != 1 else None,
                absolute=abs(work-clock))


def kinetic(p, eta):
    """Calculate E^2(p) at the flat contact in laboratory spatial momentum."""
    probe = .004
    points = np.r_[0., probe, 2*probe, p]
    grid = spatial(points[:, None], order=800)
    data = []
    for sign in (1, -1):
        values = energy2(base()*(1+sign*eta), grid, M0**2+points**2)
        e = np.sqrt(values[:3])
        curvature = 2*(e[1:]-e[0])/points[1:3]**2
        inertia = 3/(4*curvature[0]-curvature[1])
        data.append((values[3:]-values[0], inertia, e[0]))
    return data


def centroid(x, width, kinetic_matrix, mass):
    h2 = kinetic_matrix+np.diag(mass**2)
    values, u = eigh(h2)
    if values[0] <= 0:
        raise ValueError("negative squared generator")
    e = np.sqrt(values)
    wave = np.exp(-.25*(x/width)**2)
    wave /= np.linalg.norm(wave)
    times = np.array([0., 64., -64., 128., -128.])
    coeff = (u.T@wave)[:, None]*np.exp(-1j*e[:, None]*times)
    history = u@coeff
    density = abs(history)**2
    energy = ((history.conj()*(u@(e[:, None]*coeff))).sum(axis=0)).real
    norm = abs(density.sum(axis=0)-1).max()
    pos = x@density
    accel = (pos[1::2]+pos[2::2]-2*pos[0])/times[1::2]**2
    return dict(x=pos.tolist(), acceleration=accel.tolist(), even=(4*accel[0]-accel[1])/3,
                minimum=e[0], energy=energy[0], drift=abs(energy-energy[0]).max(), norm=norm)


def release(eta, v, width, count):
    length = 32*width
    x = np.arange(-count//2, count//2)*length/count
    ramp = np.sign(x)*np.minimum(abs(x), length/2-abs(x))
    gradient = .002/(6*width)
    field = np.clip(gradient*ramp, -.002, .002)
    masses = [local(j*field, eta, v)[0] for j in (0, 1, -1)]
    freq = 2*pi*abs(np.fft.fftfreq(count, length/count))
    inertia, alpha, histories = [], [], []
    for i, (dispersion, fitted, rest) in enumerate(kinetic(freq, eta)):
        matrix = circulant(np.fft.ifft(dispersion).real)
        samples = [centroid(x, width, matrix, m[i]) for m in masses]
        histories.append(samples)
        alpha.append((samples[2]["even"]-samples[1]["even"])/(2*gradient))
        inertia.append([fitted, rest])
    reversal = max(abs(t[1]["even"]+t[2]["even"]-2*t[0]["even"])/gradient
                   for t in histories)
    return dict(eta=eta, v=v, width=width, count=count, samples=histories,
                alpha=alpha, split=alpha[1]-alpha[0], gradient=gradient, inertia=inertia,
                inertia_error=max(abs(f/m-1) for f, m in inertia), reversal=reversal,
                conservation=max(max(s["norm"], s["drift"]) for h in histories for s in h))
