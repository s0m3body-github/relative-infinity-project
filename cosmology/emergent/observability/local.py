"""Closed clock, propagating field and a single oscillator species on a periodic line."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.science import evidence, verdict
from . import local_fd

AREA = Path(__file__).parent
RECIPE = "observability-local-run"
ENERGIES = ("bare", "interaction", "wave", "link", "actuator", "detector", "others")
LEDGER = ("H", "P", "charge", "matter_impulse", "actuator_work", "detector_work", "phase_gradient")


def config(case):
    factor = int(case.split("x")[1]) if "x" in case else 1
    return factor, (.5/factor, 1., 1.5, 1., 0. if case == "free" else 1/3)


def prepare(x, case):
    p, h = {"p0": (0.,0.), "plus": (.5,.5), "minus": (.5,-.5),
            "open0": (0.,0.)}.get(case.split("x")[0], (1.,0.))
    c = np.array([1-p-1j*h, p+1j*h])[:, None]
    W = np.sin(.85)/np.cosh(x*np.sin(.85)-.425j)
    amplitude = {"reverse": -3., "quiet": 0.}.get(case, 3.)*np.sqrt(config(case)[0])
    q = np.where(abs(x+1.5) <= 1, amplitude*np.cos((x+1.5)*np.pi/2)**8, 0.)
    zero = np.zeros_like(x)
    return c*W, c*W.conj(), zero.copy(), zero.copy(), q, zero.copy()


def rotate_y(a):
    return np.stack([-1j*a[1],1j*a[0]])


class Fourier:
    def __init__(self, size, n, selective=False):
        self.orient = rotate_y if selective else (lambda a:a)
        self.n = n
        k = 2*np.pi*np.fft.fftfreq(size, 1/n)
        self.d2 = -k*k
        k[size//2] = 0.  # symmetric first derivative at the unpaired mode
        self.d1 = 1j*k

    def dx(self, a):
        z = np.fft.ifft(self.d1*np.fft.fft(a))
        return z if np.iscomplexobj(a) else z.real

    def rhs(self, y, g, k, omega, w, lam, reciprocal=True):
        u, v, f, pi, q, s = y
        U, V = abs(u)**2, abs(v)**2
        Yu,Yv = self.orient(u),self.orient(v)
        R = -2*(u.conj()*Yv).imag.sum(axis=0)
        shift = 1j*lam*(U[1]-V[1])
        du = -self.dx(u)-1j*(v-V.sum(axis=0)*u)+g*f*f*Yv
        dv = self.dx(v)-1j*(u-U.sum(axis=0)*v)-g*f*f*Yu
        du[1] += shift*u[1]
        dv[1] -= shift*v[1]
        dpi = np.fft.ifft(self.d2*np.fft.fft(f)).real-omega**2*f-k*q
        if reciprocal:
            dpi -= 2*g*f*R
        return du, dv, pi, dpi, s, -w**2*q-k*f

    def step(self, y, dt, args, reciprocal):
        rates = []
        z = y
        for frac in (.5,.5,1.,0.):
            r = self.rhs(z, *args, reciprocal=reciprocal)
            rates.append(r)
            if frac:
                z = [a + frac*dt*b for a,b in zip(y,r)]
        return tuple(a+dt*(b+2*c+2*d+e)/6 for a,b,c,d,e in zip(y,*rates))


def totals(y, ops, g, k, omega, w, lam):
    # Evaluate the same continuum observables by Fourier quadrature on both solutions.
    u,v,f,pi,q,s = y
    n = ops.n
    x = (np.arange(f.size)-f.size//2)/n
    U, V = abs(u)**2, abs(v)**2
    rho = (U+V).sum(axis=0)
    pu = (u.conj()*ops.dx(u)).imag.sum(axis=0)
    pv = (v.conj()*ops.dx(v)).imag.sum(axis=0)
    overlap = (u.conj()*v).sum(axis=0)
    bare = pu-pv+2*overlap.real-U.sum(axis=0)*V.sum(axis=0)-lam*(U[1]-V[1])**2/2
    fx = ops.dx(f)
    osc = (s*s+w*w*q*q)/2
    act = (x >= -2.5) & (x < -.5)
    det = (x >= .5) & (x < 1.5)
    response = -2*(u.conj()*ops.orient(v)).imag.sum(axis=0)
    parts = [bare, g*f*f*response, (pi*pi+fx*fx+omega**2*f*f)/2,
             k*f*q, osc[act], osc[det], osc[~(act|det)]]
    z = {key:float(np.sum(a)/n) for key,a in zip(ENERGIES,parts)}
    matter = float(np.sum(pu+pv)/n)
    z.update(H=sum(z.values()), P=matter-float(np.sum(pi*fx+s*ops.dx(q))/n),
             charge=float(rho.sum()/n), X=float((x*rho).sum()/rho.sum()), Pm=matter)
    return z


def simpson(y, dt):
    return dt/3*(y[0]+y[-1]+4*y[1:-1:2].sum(axis=0)+2*y[2:-1:2].sum(axis=0))


def trial(part, initializer=None, coupling=None, aperture=False, orientation=0):
    case, method, res, sub, width = part.split("_")
    n,b,L = int(res),int(sub),int(width)
    scale,args = config(case)
    if coupling is not None:
        args = (*args[:-1],coupling)
    if orientation:
        assert orientation in (-1,1)
        args = (args[0]*orientation,*args[1:])
    g,k,omega,w,lam = args
    reciprocal = not case.startswith("open")
    x = np.arange(-L*n,L*n)/n
    ops = Fourier(x.size,n,selective=bool(orientation))
    state = prepare(x,case) if initializer is None else initializer(x,case)
    centre = L*n
    taps = np.array([centre-3*n//2, centre+n])
    dt, stride = 1/(b*n), b*n//8
    if method == "fd":
        assert reciprocal
        if orientation:
            from . import selective_fd as solver
        else:
            solver = local_fd
        advance = lambda y: solver.step(y,n,dt,*args)
    else:
        assert method == "fft"
        advance = lambda y: ops.step(y,dt,args,reciprocal)
    history, budget, signs = [], [], []
    phase_sum = np.zeros_like(x)
    tracking = []
    first = totals(state,ops,*args)
    oscillator0 = .5*w*w*state[4][taps]**2
    for i in range(6*n*b+1):
        u,v,f,pi,q,s = state
        fx = ops.dx(f)
        R = -2*(u.conj()*ops.orient(v)).imag.sum(axis=0)
        force = -2*g*np.sum(R*f*fx)/n
        work = -k*s[taps]*f[taps]
        tracking.append([force,work[0],work[1],4*g*f[centre]*fx[centre]])
        split = 2*g*f*f
        if i % stride == 0:
            z = totals(state,ops,*args)
            # Integrate the splitting as a field, differentiate only after quadrature.
            impulse, wa, wd, gradient = simpson(np.array(tracking),dt) if i else np.zeros(4)
            spatial = ops.dx((phase_sum+split)*dt/3)[centre] if i else 0.
            osc = .5*(s[taps]**2+w*w*q[taps]**2)-oscillator0
            defects = [z[key]-first[key] for key in LEDGER[:3]]
            defects += [z["Pm"]-first["Pm"]-impulse,osc[0]-wa,osc[1]-wd,spatial-gradient]
            tap = (u[:,centre]+v[:,centre]).sum()
            history.append([q[taps[1]],s[taps[1]],z["X"],np.angle(tap),abs(tap),f[taps[1]]])
            if aperture:
                window = slice(centre+3*n//4,centre+5*n//4+1)
                history[-1].extend(2*simpson(a[window],1/n) for a in (q,s))
            budget.append(defects)
            signs.append([z["Pm"]-first["Pm"],impulse,*osc,wa,wd,spatial,gradient])
        phase_sum += split*(1 if i == 0 else (4 if i%2 else 2))
        if i < 6*n*b:
            state = advance(state)
    data = np.array(history)
    phi = -np.unwrap(data[:,3])
    data[:,3] = phi-phi[0]
    drift = np.array(budget)
    peak = {key:float(np.max(abs(a))) for key,a in zip(LEDGER,drift.T)}
    worst = {key:[int(np.argmax(abs(a)))/8,float(a[np.argmax(abs(a))])]
             for key,a in zip(LEDGER,drift.T)}
    return dict(case=case, factor=scale, args=args, initial=first, final=z,
                signals=data.tolist(), amplitude=float(data[:,4].min()),
                max_step=float(np.max(abs(np.diff(phi)))), early=float(np.max(abs(data[:9,:2]))),
                peak=peak, signed_peak=worst, final_pairs=np.array(signs[-1]).tolist(),
                signed_drift=drift.tolist(), pairs=np.array(signs).tolist())


if __name__ == "__main__":
    if len(sys.argv) == 1:
        from .local_score import reduce_trials
        reduce_trials()
    else:
        part = sys.argv[1]
        try:
            with np.errstate(over="raise",invalid="raise",divide="raise"):
                row = trial(part)
                json.dumps(row,allow_nan=False)
        except (ValueError,ArithmeticError) as err:
            row = dict(lost=str(err))
        evidence("reading",row)
        verdict("gap" if "lost" in row or max(row["peak"].values()) >= 1e-6 else "diagnostic")
