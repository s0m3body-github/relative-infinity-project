"""Laboratory-supported radial faces, nearest links and reciprocal scalar fields."""
from math import asin, ceil, pi, sqrt
import numpy as np
from scipy.optimize import brentq
from scipy.sparse import bmat, coo_matrix, diags, vstack
from ..cavity import cavity as c, recoil

ENERGY, TIME = recoil.ENERGY, recoil.TIME
MODES = ("profile", "uniform", "detuned")
PORTS = ("layer", "patch")
PERIODS = (0, 2, 8, 16)
PITCH = recoil.PITCH
INERTIA = (13/6)/(1+sqrt(1-.78**2))


class Chain:
    def __init__(self, kind, variant, held, n, cycles=0):
        self.mat = mat = c.material(kind, variant, held)
        self.n, self.cycles = n, cycles
        dx, self.dt = 1/n, .5/n
        self.faces = r = np.arange(6*n, 10*n)*dx+dx/2
        g = c.shape(8, r)[0]
        self.C = C = INERTIA*mat["mass"]*g
        self.m = m = len(r)
        self.root = np.sqrt(C*dx)
        # B is the divergence of face flux divided by the node radius.
        R = np.arange(6*n, 10*n+1)*dx
        h = -np.diff(np.r_[0., g, 0.])/(dx*R)
        p = brentq(lambda p: h@np.sin(p*R), .4, .7, xtol=2e-15)
        self.omega = w = 2*np.sin(dx*p/2)/dx
        self.theta = 2*asin(self.dt*w/2)
        self.steps = round(2*pi*cycles/self.theta)
        # Keep a reflection from the wall away from both probes.
        self.wall = 160+ceil(self.steps*self.dt/2)
        self.dim = d = self.wall*n-1
        self.rate = rate = 2*n
        self.probes = np.array(recoil.RADII)*n-1
        self.beta = mat["weight"]
        mus = mat["mu"]
        if np.any((mus > 0) & (mus <= w)) or np.any(self.beta <= 0):
            raise ValueError("outside single open channel or singular mass")
        self.common, = np.flatnonzero(mus == 0.)
        j = np.arange(1, d+1)*dx
        self.scale = np.sqrt(dx*self.beta)
        # Exact outgoing Green function of the line, split at the forcing layer.
        def solution(mu):
            k = 2*np.arcsin(dx*np.sqrt(complex(w*w-mu*mu))/2)/dx
            small = np.minimum.outer(R, R)
            large = np.maximum.outer(R, R)
            G = dx*np.sin(k*small)*np.exp(1j*k*large)/np.sin(k*dx)
            inside = dx*G.real@h
            left = j < 6
            right = j > 10
            a = np.empty_like(j)
            a[left] = inside[0]*(np.sin(k*j[left])/np.sin(k*6)).real
            a[right] = inside[-1]*np.exp(1j*k*(j[right]-10)).real
            a[~(left | right)] = inside
            return a
        u = np.array([solution(mu) for mu in mus])
        # Normalize by square roots of the kinetic masses. Only nearest links
        # and a face's two bounding nodes communicate in one time step.
        idx = np.arange(m)
        start = 6*n-1
        B = coo_matrix((np.r_[-g/R[:-1], g/R[1:]]/dx,
                        (np.r_[start+idx, start+idx+1], np.tile(idx, 2))), shape=(d, m)).tocsr()
        self.number = np.max(abs((B.T@j)*dx))
        U = (self.scale[:, None]*u).ravel()
        back = vstack([B*s for s in self.scale])@diags(1/self.root)
        self.spring = w**2+(back.T@U)/self.root
        self.floor = np.min(self.spring-self.beta.sum()*g*g/(C*R[1:]*R[:-1]))
        self.mean = (C@self.spring)/C.sum()
        self.mode = np.r_[self.root, U]
        self.norm = np.linalg.norm(self.mode)
        self.mode /= self.norm
        T = .5*C[:-1]*C[1:]/(C[:-1]+C[1:])
        D = diags([-1., 1.], [0, 1], shape=(m-1, m))@diags(1/self.root)
        link = D.T@diags(T/dx)@D
        off = np.full(d*len(mus)-1, -1/dx**2)
        off[d-1::d] = 0.
        field = diags([off, np.repeat(mus**2+2/dx**2, d), off], [-1, 0, 1])
        self.L = bmat([[link+diags(self.spring), -back.T], [-back, field]], format="csr")
        self.asymmetry = abs(self.L-self.L.T).max()
        self.bound = abs(self.L).sum(axis=1).max()*self.dt**2
        if self.bound >= 4 or self.floor <= 0:
            raise ValueError("step or restoring bound")

    def operator(self, mode):
        if mode in PORTS or mode == "profile":
            return self.L
        delta = {"uniform": self.mean-self.spring,
                 "detuned": np.full(self.m, self.omega**2*(1.05**2-1))}[mode]
        return self.L+diags(np.r_[delta, np.zeros(len(self.mode)-self.m)])

    def residual(self, mode="profile"):
        return np.linalg.norm(self.operator(mode)@self.mode-self.omega**2*self.mode)

    def energy(self, x, y, operator=None):
        v = (y-x)/self.dt
        L = self.L if operator is None else operator
        return float((v@v+x@(L@y))/2)

    def evolve(self, mode, keep=False):
        L = self.operator(mode)
        steps, rate, dt = self.steps, self.rate, self.dt
        m = self.m
        pumping = mode in PORTS
        if not pumping and steps:
            raise ValueError("launch with preset field")
        active = (abs(self.faces-8) < 1) if mode == "patch" else np.ones(m, bool)
        force = self.root*active
        sector = np.zeros_like(self.mode)
        sector[:m] = force
        if steps:
            k = np.arange(steps+1)
            pulse = np.sin(pi*k/steps)**2*np.cos(self.theta*(k-steps))
            # The endpoint values are exactly zero.
            pulse[[0, -1]] = 0.
        else:
            pulse = np.array([1/dt])
        if not pumping:
            sector = self.mode
        x = np.zeros_like(sector)
        prev = x.copy()
        inputs = []
        # An impulse at step zero does work with the centered velocity too.
        drive = dt**2*sector
        target = np.empty((steps+TIME*rate+1, 2, len(self.beta)))
        errors = []
        projected = []
        end = len(target)-1
        for k in range(end+1):
            target[k] = (x[m:].reshape(-1, self.dim)[:, self.probes]/self.scale[:, None]).T
            after = 2*x-prev-dt**2*(L@x)
            if k <= steps:
                after += pulse[k]*drive
                inputs.append(.5*pulse[k]*(sector@(after-prev)))
            if k in (steps, steps+rate, steps+64*rate, end):
                errors.append(self.energy(x, after, L))
                a, b = self.mode@x, self.mode@after
                projected.append(((b-a)**2/dt**2+self.omega**2*a*b)/2)
            prev, x = x, after
        work = sum(inputs)
        factor = sqrt(ENERGY/work)
        target *= factor
        ledger = np.array(errors)*factor**2
        released = target[steps:]
        sample = released[::rate//8]
        interior, exterior = np.max(abs(released[:, :, self.common]), axis=0)
        outgoing = abs(target[:, 1, self.common])
        # A face bordering radius 10 can first force that node after its kick.
        before = outgoing[:20*self.n+1]
        late = released[47*rate:, 1, self.common]
        record = dict(mode=mode, n=self.n, cycles=self.cycles, steps=steps, duration=steps*dt,
                      work=work*factor**2, positive=sum(max(v, 0.) for v in inputs)*factor**2,
                      returned=-sum(min(v, 0.) for v in inputs)*factor**2,
                      force=np.max(abs(pulse))*factor*(force@self.root) if pumping else None,
                      factor=factor, ledger=ledger.tolist(), defect=max(abs(ledger/ENERGY-1)),
                      projection=(np.array(projected)/work).tolist(), fraction=projected[0]/work,
                      precursor=max(before), pulse=max(outgoing), interior=interior, exterior=exterior,
                      leak=exterior/interior, late=max(abs(late))/interior,
                      drift=abs(projected[-1]-projected[0])/work)
        if keep:
            record["field"] = sample.tolist()
        return record


def trial(kind, variant, held, n):
    s = Chain(kind, variant, held, n)
    errors = {mode: s.residual(mode) for mode in MODES}
    rows = {mode: s.evolve(mode) for mode in MODES}
    ref = c.zero(8, 96)
    flags = []
    if s.number >= 1e-12 or s.asymmetry >= 1e-9 or s.floor <= 0 or errors["profile"] >= 1e-8:
        flags.append("local")
    if min(errors[k] for k in MODES[1:]) <= 1e-9:
        flags.append("replacement")
    if not (rows["profile"]["leak"] < 1e-6 and rows["profile"]["leak"] < rows["uniform"]["leak"]
            and rows["detuned"]["leak"] > .01):
        flags.append("exterior")
    if max(r["defect"] for r in rows.values()) >= 1e-8:
        flags.append("energy")
    return dict(kind=kind, variant=variant, held=held, n=n, inertia=INERTIA, omega=s.omega, reference=ref,
                temporal=s.theta/s.dt, number=s.number, symmetry=s.asymmetry, floor=s.floor, bound=s.bound,
                residual=errors, mean=s.mean, springs=s.spring.tolist(), mass=s.mat["mass"],
                results=rows, flags=flags)
